# DustEvoLib

DustEvoLib は、星間ダストの進化を計算する C99 のスタンドアロンライブラリです。初期化時に **Elemental**（Dwek–Asano 系）または **Species**（Zhukovska 系）を選びます。

| モード | 呼び出し側が保持する状態 | 更新 API |
| --- | --- | --- |
| `DUSTLIB_ELEMENTAL` | 元素ごとの固相質量 | `dustlib.h` の降着、破壊、恒星放出物の凝縮 |
| `DUSTLIB_SPECIES` | 粒子または円環ごとの `DustLibZhukovska2008State` | `dustlib_zhukovska2008.h` の `DustLibTrySpecies*` |

Elemental で利用できる過程と、その主なエントリポイントは以下のとおりです。

| 過程 | 主なエントリポイント | 節 |
| --- | --- | --- |
| 星間空間での降着成長 | `DustLibTryAccretionTimescale`, `DustLibTryAccretionGrowthRate`, `DustLibTryAccretionIncrements` | [降着成長](#降着成長) |
| 超新星衝撃波による破壊 | `DustLibTryDestructionFractionPerEvent`, `DustLibTryDestructionRate`, `DustLibTryDestructionTimescaleDiagnostic` | [超新星衝撃波による破壊](#超新星衝撃波による破壊) |
| 熱スパッタリング | `DustLibTryThermalSputteringFraction` | [熱スパッタリング](#熱スパッタリング) |
| 恒星放出物中での凝縮 | `DustLibTryCondense`, `DustLibTryClassifyAGBEjecta` | [恒星放出物中での凝縮](#恒星放出物中での凝縮) |

## ビルドとテスト

```sh
make
make check
```

`include/dustlib.h` をインクルードし、`build/libdustlib.a` と `-lm` をリンクします。依存するのは C 標準ライブラリと libm だけです。Makefile では `CC`、`AR`、`CPPFLAGS`、`CFLAGS`、`BUILD_DIR` を指定できます。同じ `BUILD_DIR` を使うビルドは一度に 1 つだけにしてください。コンパイラのコマンドやフラグを変えるとアーカイブを再ビルドします。

ライブラリは浮動小数点演算の結合順の変更や縮約（FMA 化）を行わずに、ソースの式どおりに評価します。コンパイルとテストのコマンドには、GCC では `-fno-fast-math -ffp-contract=off`、Intel oneAPI では `-fp-model=strict` を付加します。ライブラリのオブジェクトは LTO なしでビルドします。浮動小数点環境は呼び出し側のものをそのまま使います。

コンパイラ間で結果がビット単位で一致することは、次のように確認できます。

```sh
make check BUILD_DIR=build/gcc CC=gcc
make check BUILD_DIR=build/icx CC=icx
build/gcc/test_dustlib --trace >build/gcc/results.tsv
build/icx/test_dustlib --trace >build/icx/results.tsv
cmp build/gcc/results.tsv build/icx/results.tsv
```

## 使い方

### 初期化

`DustLibRunParams` をゼロ初期化し、`DustLibSetRunParamMode(&params, mode)` でモードを選びます。モードを選ぶたびにダストが有効になり、局所モデルのパラメータは Elemental の既定値または Species 用のゼロ初期値に戻ります。上書きはモード選択の後に行います。

- **Elemental** では `DustLibSetRunParamElements` でホストの元素数、元素ロールのインデックス、原子量、太陽金属量を渡します。局所モデルのパラメータは必要に応じて `DustLibSetRunParamLocal` で上書きします。既存の `DustLibSetRunParamProfile(&params, DUSTLIB_STANDARD)` は Elemental を選択します。
- **Species** では組成がダスト種ごとに定義されています。元素レイアウトの設定は不要です。分子雲と CNM の条件は粒子やステップごとに変えられるよう、成長・破壊の呼び出しに渡します。

どちらのモードも `DustLibInitialize(&params, &model)` でモデルを生成し、`DustLibGetMode(model)` で選択を確認できます。モデルは読み取り専用で、使い終わったら `DustLibFree` を呼びます。同じプロセスで異なるモードのモデルを同時に使えます。ダストを無効にする場合は、モードを選んだ後に `DustLibSetRunParamEnabled(&params, false)` を呼びます。

### 呼び出しの約束事

- 各計算はステータスを返し、成功したときだけ出力を書き込みます。
- 時間尺度は、過程が働かない場合に `DBL_MAX`、率がゼロになる場合に正の無限大を返すことがあります。
- 凝縮は有限の符号付き放出物質量を受け付けます。有限ステップの降着増分の計算には、非負の全質量と固相質量を与えます。
- Species の成長と元素収支制限に渡す `total` は、元素ごとに気相と固相を足した総量です。`h` は水素の質量です。円環モデルでは水素と他の元素、ダスト状態を同じ単位の面密度で渡せます。
- 粒子ごとの SN 破壊には金属の質量分率を渡し、SN 1 回相当あたりの破壊割合を得ます。連続的な SN 破壊率の計算と冷相分率を使う降着成長には、太陽比の金属量を渡します。
- 放出物の重み付け、SN イベントの統計、時間積分は呼び出し側の責任です。

## 物理過程

### 支配方程式

Elemental は元素ごとに固相（ダスト）の質量を追います。元素 $`i`$ の全質量（気相＋固相）を $`M_i`$、そのうち固相の質量を $`M_{\mathrm{d},i}`$ とすると、ダストの質量は次の式に従って変化します。

```math
\frac{dM_{\mathrm{d},i}}{dt}
= \underbrace{\sum_s \dot{M}^{\mathrm{cond}}_{i,s}}_{\text{凝縮}}
+ \underbrace{\left(1 - \frac{M_{\mathrm{d},i}}{M_i}\right)\frac{M_{\mathrm{d},i}}{\tau_{\mathrm{acc}}}}_{\text{降着成長}}
- \underbrace{\frac{M_{\mathrm{d},i}}{\tau_{\mathrm{SN}}}}_{\text{SN 破壊}}
- \underbrace{\frac{M_{\mathrm{d},i}}{\tau_{\mathrm{sp}}}}_{\text{熱スパッタリング}}
- \underbrace{\frac{M_{\mathrm{d},i}}{M_{\mathrm{gas}}}\,\psi}_{\text{星形成による消費}}
```

各項の意味と、ライブラリが返す量は次のとおりです。

| 項 | 意味 | ライブラリが返す量 |
| --- | --- | --- |
| 凝縮 | 発生源 $`s`$（SN II、SN Ia、炭素過剰／酸素過剰の AGB 星）の放出物 $`\dot{M}^{\mathrm{ej}}_{i,s}`$ のうち固相になる量。多くの元素では凝縮効率 $`f_{i,s}`$ を用いて $`\dot{M}^{\mathrm{cond}}_{i,s} = f_{i,s}\,\dot{M}^{\mathrm{ej}}_{i,s}`$ | 放出物に対する凝縮量 |
| 降着成長 | 気相の金属がダストに付着して成長する。$`\tau_{\mathrm{acc}}`$ は降着の時間尺度 | 時間尺度 $`\tau_{\mathrm{acc}}`$、成長率、有限ステップの増分 |
| SN 破壊 | 超新星衝撃波によるダストの破壊。$`\tau_{\mathrm{SN}} = M_{\mathrm{gas}} / (\epsilon\, m_{\mathrm{swept}}\, R_{\mathrm{SN}})`$（$`\epsilon`$: 破壊効率、$`m_{\mathrm{swept}}`$: SN 1 回あたりの掃引質量、$`R_{\mathrm{SN}}`$: SN 率） | SN 1 回あたりの破壊割合、破壊率、時間尺度 |
| 熱スパッタリング | 高温ガス中でイオンの衝突によりグレインが削られる。$`\tau_{\mathrm{sp}} = \tau_a / 3`$ | ステップ中に失われる質量の割合 |
| 星形成による消費 | 星形成率 $`\psi`$ に比例してガスとともにダストが星に取り込まれる | なし（呼び出し側で扱う） |

ライブラリは各項を個別に返すだけで、この式の時間積分、放出物の重み付け、星形成による消費は呼び出し側が担います。粒子ごとの計算では SN 1 回相当あたりの破壊割合を使います。冷たいガスの割合を使うモードでは、降着成長の項にその割合が掛かります。以下では各項を順に説明します。

### Zhukovska et al. (2008)

`dustlib_zhukovska2008.h` の状態配列は、2008 年版の 12 成分と拡張の 3 成分を合わせた 15 成分です。
各円環またはガス粒子の `DustLibZhukovska2008State` を呼び出し側が保持し、
`DustLibZhukovska2008Project` で元素別の固相量を求めます。循環、星形成、放出物の重み付けも呼び出し側が処理します。

Species モデルを生成した後は、`DustLibTrySpeciesGrow` と `DustLibTrySpeciesDestroy` で状態を更新します。CNM・包有鉄のオプションを使う場合は `DustLibZhukovskaISMParams` を渡し、2008 年版のみを使う場合は `NULL` を渡します。同じ状態の成長・破壊・再開には同じ拡張フラグを使います。分子雲と CNM の局所条件はステップごとに更新できます。包有鉄を含む状態を 2008 年版の破壊処方に渡すと、包有鉄にも破壊が適用されます。状態を保存するホストは、読込時に照合できるよう、保存形式の版、成分数、拡張設定を記録します。

恒星からの供給には `DustLibTrySpeciesSNYield`、`DustLibTrySpeciesAGBYield`、`DustLibTrySpeciesAGBIntegratedYield` を使えます。ダスト無効時も入力を検査し、有効な入力なら成長と破壊は状態を変更せず、供給量はゼロです。AGB 積分には非 NULL の IMF 関数が必要で、ダスト無効時はその関数を実行しません。既存の `DustLibZhukovska2008*` と `DustLibZhukovskaISM*` は、モデルの初期化を必要としない入口としても使えます。

- `DustLibZhukovska2008SNYield` は式 (16)–(21) と表5の凝縮効率を用います。
  `DustLibZhukovska2008AGBYield` は付録 A.1 の収量を初期質量と金属質量分率で線形補間します。
  初期質量の適用範囲は 0.8–8 M☉ で、表の端から適用範囲の端までは最寄りの収量を使います。
  金属質量分率も表の端で固定します。`DustLibZhukovska2008AGBIntegratedYield` は、
  呼び出し側から初期質量関数を受け取り、表の質量格子で区間を分けて積分します。
- `DustLibZhukovska2008Grow` は式 (31)、(42)、(45) と、§4.3 の初期凝縮率の近似を使います。
  1 ステップの間は雲から戻る物質の凝縮率を固定し、式 (42) を指数緩和として積分します。
  呼び出し側は各ステップの分子雲の ISM 質量割合（0 から 1）を `cloud_fraction` に渡せます。
  正の時間幅では、割合 0 で交換がゼロ、割合 1 で有限ステップの交換割合が 1 になる極限を使います。
  式 (45) が負の成長を予測する場合は成長をゼロとし、気相元素の残量で増加量を制限します。
  恒星由来のダストも成長の種になり、新たに凝縮した質量は分子雲由来の成分に加えます。
  元素への換算では、恒星由来のシリケートにも §4.3.1 の平均組成を使います。
- `DustLibZhukovska2008Destroy` は式 (24) と表5の寿命を使います。
  既定の参照 ISM 面密度は 9.7 M☉ pc⁻²、SN 率は 1.84 × 10⁻¹¹ pc⁻² yr⁻¹ で、表1のモデル値です。
  入力は区間内の超新星数を ISM 質量 (M☉) で割った値です。

[Zhukovska et al. (2008)](https://arxiv.org/html/0706.1155) · [AGB 収量表 A.1](https://www.aanda.org/articles/aa/pdf/2008/08/aa7789-07.pdf#page=29)

#### 冷たい中性ガスでの成長と金属鉄の包有物

`DustLibZhukovskaISMGrow` と `DustLibZhukovskaISMDestroy` は、2008 年モデルに次の処方を個別に追加できます。`DustLibZhukovskaISMDefaultParams` では両方とも無効です。状態配列の長さは `DUSTLIB_ZHUKOVSKA_COMPONENTS` で、分子雲・恒星起源の 12 成分に、CNM シリケート、CNM 金属鉄、包有鉄の 3 成分が加わります。ホストは拡張成分も含めて輸送し、輸送や混合後に `DustLibZhukovskaISMLimit` で元素の上限を適用します。

- `use_cnm_silicate` は冷たい中性ガス（CNM）で、既存のシリケートに気相の Si などを降着させます。Si を成長率の鍵元素とし、2008 年モデルのシリケート組成に従って各元素の残量で成長を制限します。付着係数は 300 K 以下で 1、300 K を超えると 0 です。クーロン集束を含む有効半径の既定値は 7.7 nm です。[Zhukovska et al. (2016), 式 (5)–(9)・表 2](https://doi.org/10.3847/0004-637X/831/2/147)
- `use_iron_inclusions` は 300 K 未満の CNM で自由な金属鉄を成長させ、有効半径の既定値に 0.038 nm を使います。これはクーロン集束を含む断面積の換算値です。2008 年モデルのシリケート格子内の Fe はそのまま追跡し、2018 年の基準値 70% は金属鉄に対する包有率として適用します。成長・破壊の更新で金属鉄を即時に再配分します。自由な金属鉄はシリケートと同じ超新星衝撃波の生存率を使い、包有鉄は衝撃波による直接の損失を受けません。[Zhukovska et al. (2018), §4.3](https://doi.org/10.3847/1538-4357/aab438)

CNM の質量割合は全 ISM に対する値で、分子雲の割合との和は 1 以下です。CNM の水素核数密度と温度は既定で 30 cm⁻³ と 100 K です。既定の CNM 質量割合 0.2 は円環平均の試算に用いる設定値です。CNM のロジスティック成長式を、ステップ時間にその割合を掛けた有効時間で積分します。成長は分子雲、CNM シリケート、CNM 金属鉄の順に評価し、共通の元素収支を使います。この近似では円環内がよく混合すると仮定し、CNM での個別のガス履歴や包有物の形成・解放の時間尺度は扱いません。

### 降着成長

#### 時間尺度

`DUSTLIB_STANDARD` の既定は、密度と温度のしきい値つきの局所成長計算（`DUSTLIB_GROWTH_LOCAL_THRESHOLDS`）です。`DustLibAccretionInput.density_cm3` には水素原子核の数密度 $`n_{\mathrm{H}}`$ を与えます。cgs 単位では

```math
n_{\mathrm{H}} = \frac{\rho X_{\mathrm{H}}}{m_{\mathrm{H}}}
```

です。ここで $`\rho`$ はガスの全質量密度、$`X_{\mathrm{H}}`$ は水素の質量分率、$`m_{\mathrm{H}}`$ は水素原子の質量です。時間尺度は

```math
\tau_{\mathrm{acc}} = \tau_0 \left(\frac{Z_{\mathrm{ref}}}{Z}\right) \left(\frac{100\ \mathrm{cm^{-3}}}{n_{\mathrm{H}}}\right) \left(\frac{50\ \mathrm{K}}{T}\right)^{1/2}
```

です。$`\tau_0`$ は `accretion_timescale_yr`、$`Z`$ は金属の質量分率（絶対値）です。水素密度の扱いと既定の参照金属量 $`Z_{\mathrm{ref}} = 0.02`$ は Asano et al. (2013) に従います。[Asano et al. (2013), §2.3 and Eq. (20)](https://ui.adsabs.harvard.edu/abs/2013EP%26S...65..213A/abstract)

`DustLibLocalParams.growth_mode` に `DUSTLIB_GROWTH_COLD_FRACTION` を指定すると、冷たいガスの割合 $`f_{\mathrm{cold}}`$ を使うモードになります。$`f_{\mathrm{cold}}`$ の既定値は 0.1 で、[0, 1] の値を受け付けます。このモードでは $`n_{\mathrm{H}} = 100\ \mathrm{cm^{-3}}`$、$`T = 50\ \mathrm{K}`$ で時間尺度を評価し、成長率に $`f_{\mathrm{cold}}`$ を掛けます。

```math
\tau_{\mathrm{acc}} = \tau_0 \frac{Z_{\mathrm{ref}}}{Z}, \qquad
\dot{M}_{\mathrm{d},i}^{\mathrm{acc}} = f_{\mathrm{cold}} \left(1 - \frac{M_{\mathrm{d},i}}{M_i}\right) \frac{M_{\mathrm{d},i}}{\tau_{\mathrm{acc}}}
```

$`Z`$ は `DustLibAccretionInput.metallicity_over_solar` に元素レイアウトの太陽金属質量分率を掛けて求めます。

どちらの成長モードでも、$`Z_{\mathrm{ref}}`$ は `DustLibLocalParams.accretion_reference_metal_mass_fraction` で上書きできます。値は有限で (0, 1] の範囲でなければなりません。金属量に依存する計算では、有限・非負の金属量を与えます。ガス金属量がゼロの場合、他の条件を満たす計算は無限大の時間尺度とゼロの成長を返します。$`1 - M_{\mathrm{d},i}/M_i`$ は非負に制限します。

金属量に依存しない設定では、利用条件を満たすと設定した固定の時間尺度を使います。

#### 有限ステップの成長量

`DustLibTryAccretionIncrements` は、年単位の有限ステップ $`\Delta t`$ における結合した成長量 $`\Delta_i`$ を返します。全質量、固相質量、増分は設定した元素レイアウトに従い、同じ質量単位を使います。

**難揮発性元素**: Mg、Si、S、Ca、Fe の陽的 Euler 増分は、それぞれ対応する気相の量で上限を設けます。

```math
\Delta_i = \min\left[\left(1 - \frac{M_{\mathrm{d},i}}{M_i}\right)\frac{M_{\mathrm{d},i}}{\tau_{\mathrm{acc}}}\Delta t,\ M_i - M_{\mathrm{d},i}\right], \qquad i \in \{\mathrm{Mg, Si, S, Ca, Fe}\}
```

**酸素**: 酸素の要求量は、$`A_j`$ を設定した原子量として

```math
\Delta_{\mathrm{O}} = 16 \sum_{j \in \{\mathrm{Mg, Si, S, Ca, Fe}\}} \frac{\Delta_j}{A_j}
```

です。酸素が足りない場合は、寄与するすべての難揮発性元素の増分に同じ縮小率を掛けます。初期の固相酸素がゼロでも酸素は固相に入れます。

**炭素**: 炭素は他と独立に、同じ成長時間尺度と次の枯渇因子で成長します。

```math
\max\left(0,\ 1 - \frac{M_{\mathrm{d},\mathrm{C}}}{f_{\mathrm{C,max}}\, M_{\mathrm{C}}}\right)
```

$`f_{\mathrm{C,max}}`$ は `DustLibLocalParams.carbon_max_fraction` で、0 から 1 の間に設定できます。Jenkins (2009) の Table 4 は $`\delta_{\mathrm{C}}(F_*=1) = -0.213`$ dex を与えます。対応する気相の割合は $`10^{\delta_{\mathrm{C}}}`$ なので、既定値は $`f_{\mathrm{C,max}} = 1 - 10^{-0.213} = 0.38764960827522654`$ です。[Jenkins (2009), Table 4](https://ui.adsabs.harvard.edu/abs/2009ApJ...700.1299J/abstract) 炭素量がすでにその上限を超えている場合、成長はゼロです。

物理的に妥当な初期量であれば、有限の増分を固相質量に binary64 で加えても上限を超えません。オプションの診断出力は、元素ロールごとの上限の適用と酸素による縮小を報告します。全質量を超えた量は、時間ステップがゼロでも数えます。

この関数は上限つきの陽的 Euler 増分を返すので、呼び出し側のモデルは既存の時間積分をそのまま使え、同じ状態から増加と減少を評価できます。1 元素の成長率は `DustLibTryAccretionGrowthRate` で求められます。

### 超新星衝撃波による破壊

SN 破壊の時間尺度は

```math
\tau_{\mathrm{SN}} = \frac{M_{\mathrm{gas}}}{\epsilon\, m_{\mathrm{swept}}\, R_{\mathrm{SN}}}
```

です（$`\epsilon`$: 破壊効率、$`m_{\mathrm{swept}}`$: SN 1 回あたりの掃引質量、$`R_{\mathrm{SN}}`$: SN 率）。金属量に依存する超新星破壊では、`DUSTLIB_STANDARD` は局所イベントと連続的な率の両方に Asano et al. (2013) の掃引質量を使います。

```math
\frac{m_{\mathrm{swept}}}{M_\odot} = 1535\, \left(\frac{n_{\mathrm{SN}}}{\mathrm{cm^{-3}}}\right)^{-0.202} \left(\frac{Z}{Z_\odot} + 0.039\right)^{-0.289}
```

$`n_{\mathrm{SN}}`$ は `DustLibLocalParams.sn_ambient_density_cm3` から読みます。既定値は 1.0 で、使用時には正の有限値でなければなりません。

### 熱スパッタリング

`DustLibTryThermalSputteringFraction` は、ガスの質量密度 [g cm⁻³]、ガス温度 [K]、代表的なグレイン半径 [µm]、ステップの長さ [yr] を受け取り、失われる固相質量の割合を返します。モデルは引数に取りません。ガス密度 $`\rho`$、温度 $`T`$、半径 $`a`$ に対して、半径の時間尺度は

```math
\tau_a = 1.7\times10^{8}\ \mathrm{yr} \left(\frac{a}{0.1\ \mu\mathrm{m}}\right) \left(\frac{10^{-27}\ \mathrm{g\,cm^{-3}}}{\rho}\right) \left[1 + \left(\frac{2\times10^{6}\ \mathrm{K}}{T}\right)^{2.5}\right]
```

で、対応する質量の時間尺度は $`\tau_{\mathrm{sp}} = \tau_a / 3`$ です。条件と代表半径を固定したとき、時間 $`\Delta t`$ の間に失われる割合は

```math
\frac{\Delta M_{\mathrm{d},i}}{M_{\mathrm{d},i}} = 1 - \exp\left(-\frac{3\,\Delta t}{\tau_a}\right)
```

です（実装では `-expm1(-3 Δt / τₐ)` で評価します）。[McKinnon et al. (2017), Eqs. (2)–(3)](https://ui.adsabs.harvard.edu/abs/2017MNRAS.468.1505M/abstract)

半径が正であれば、密度、温度、時間のいずれかがゼロのとき損失はゼロです。負または非有限の入力と半径ゼロは `DUSTLIB_INVALID_INPUT` を返します。どのガス条件と時間を使うかは呼び出し側が決め、返された割合を各元素の固相量に適用します。

### 恒星放出物中での凝縮

ホストは、重み付け前の AGB 放出物をホストの質量単位で `DustLibTryClassifyAGBEjecta` に渡します。DustEvoLib は設定した原子量で C と O の質量を個数に換算し、ASURA と同じ個数の下限 $`10^{-20}`$ を適用します。C/O 比が 1 より大きければ炭素過剰、それ以外（NaN を含む）は酸素過剰とします。

炭素過剰の AGB 放出物では、`DUSTLIB_STANDARD` は過剰炭素の質量に炭素の凝縮効率 $`f_{\mathrm{C},s}`$ を掛け、下限ゼロで切ります（$`s`$ は炭素過剰の AGB 星）。

```math
\dot{M}^{\mathrm{cond}}_{\mathrm{C},s} = \max\left[0,\ f_{\mathrm{C},s} \left(\dot{M}^{\mathrm{ej}}_{\mathrm{C},s} - 0.75\, \dot{M}^{\mathrm{ej}}_{\mathrm{O},s}\right)\right]
```

放出物と凝縮量は同じ質量単位です。

## 成長モデルの未解決点

- 硫黄は現在、酸素の要求量に寄与しています。観測される硫黄の枯渇は視線ごとに異なり、酸素を含まないグレインで成長するなら酸素収支への寄与は変わります。[Jenkins (2009), §9](https://ui.adsabs.harvard.edu/abs/2009ApJ...700.1299J/abstract)

## 過去の計算の再現

ライブラリ切り出し前の ASURA `8afe6947` と `dust_one_zone` `c5955e5d` に対応する式は、旧版の履歴にあります。再現時は、計算に使ったホスト側のコミットと DustEvoLib の版を組にして使います。 [旧プロファイルを含む版](https://github.com/babajn/DustEvoLib/tree/d63a2028305a939eb15ee989b1c62d800c790cbd)

## 参考文献

実装した処方、ASURA への組み込み、検証に使った論文の NASA ADS 書誌リンクと PDF の取得元を文献一覧にまとめています。PDF は `reference/` にローカル保存します。 [文献一覧](reference/index.tsv)

## ライセンス

MIT License です。詳しくは [LICENSE](LICENSE) を参照してください。
