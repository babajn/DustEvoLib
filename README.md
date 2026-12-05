# DustEvoLib

DustEvoLib は、星間ダストの進化を計算する C99 ライブラリです。初期化時に、元素ごとの固相量を追う Elemental と、ダスト種ごとの質量を追う Species を選べます。

| モード | ホストが保持する状態 | 公開ヘッダー |
| --- | --- | --- |
| [Elemental](#elemental)（Dwek–Asano 系） | 元素ごとの固相質量 | [`dustlib.h`](include/dustlib.h) |
| [Species](#species)（Zhukovska 系） | ガス粒子・円環ごとのダスト種別質量 | [`dustlib_species.h`](include/dustlib_species.h) |

[ビルドとテスト](#ビルドとテスト) · [初期化](#初期化) · [恒星ダスト収量表](#恒星ダスト収量表) · [熱スパッタリング](#熱スパッタリング) · [参考文献](#参考文献)

## ビルドとテスト

```sh
make
make check
```

どちらのモードも同じ `build/libdustlib.a` を `-lm` とともにリンクします。依存先は C 標準ライブラリと libm です。

## 使い方

### 初期化

1. `DustLibRunParams` をゼロ初期化し、`DustLibSetRunParamMode(&params, mode)` に `DUSTLIB_ELEMENTAL` または `DUSTLIB_SPECIES` を渡します。
2. [Elemental](#elemental) は元素レイアウトを設定し、必要なら成長・破壊のパラメータを上書きします。[Species](#species) の分子雲・冷たい中性ガス（CNM）の条件は成長・破壊の呼び出し時に渡します。
3. `DustLibInitialize(&params, &model)` でモデルを生成します。`DustLibGetMode(model)` で選択を確認でき、使い終わったモデルは `DustLibFree(model)` で解放します。

モードを選ぶたびにダストが有効になり、局所モデルの設定は選んだモードの初期値に戻ります。設定を上書きする場合や、`DustLibSetRunParamEnabled(&params, false)` でダストを無効にする場合は、モード選択の後に行います。生成したモデルは読み取り専用で、異なるモードのモデルを同じプロセスから使えます。

### 呼び出しの約束事

計算 API のステータスが `DUSTLIB_OK` のときに結果を使います。元素量とダスト質量の保持・輸送、星形成による取り込み、放出物と超新星（SN）イベントの配分はホストが担います。

## Elemental

### Elemental の設定と API

`DustLibSetElementalLayout` にホストの元素数、元素ロールと配列インデックスの対応、原子量、太陽金属質量分率を渡します。必要に応じて `DustLibSetElementalLocalParams` で `DustLibLocalParams` を上書きします。

モードを使う計算関数は `DustLibTryElemental*` または `DustLibTrySpecies*` という名前です。

| 過程 | API |
| --- | --- |
| [降着成長](#降着成長) | `DustLibTryElementalAccretionTimescale`、`DustLibTryElementalAccretionGrowthRate`、`DustLibTryElementalAccretionIncrements` |
| [超新星衝撃波による破壊](#超新星衝撃波による破壊) | `DustLibTryElementalDestructionFractionPerEvent`、`DustLibTryElementalDestructionRate`、`DustLibTryElementalDestructionTimescaleDiagnostic` |
| [恒星放出物中での凝縮](#恒星放出物中での凝縮) | `DustLibTryElementalCondense`、`DustLibTryElementalClassifyAGBEjecta` |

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

$`s`$ は恒星放出物の発生源で、SN II、SN Ia、炭素過剰または酸素過剰の AGB 星に対応します。多くの元素の凝縮量は放出量に凝縮効率 $`f_{i,s}`$ を掛けて求めます。星形成率 $`\psi`$ による消費は、ホストが時間発展の計算に加えます。高温ガスでの損失には共通の[熱スパッタリング](#熱スパッタリング)を利用できます。

### 降着成長

#### 時間尺度

Elemental の既定は、密度と温度のしきい値つきの局所成長計算（`DUSTLIB_GROWTH_LOCAL_THRESHOLDS`）です。`DustLibAccretionInput.density_cm3` には水素原子核の数密度 $`n_{\mathrm{H}}`$ を与えます。cgs 単位では

```math
n_{\mathrm{H}} = \frac{\rho X_{\mathrm{H}}}{m_{\mathrm{H}}}
```

です。ここで $`\rho`$ はガスの全質量密度、$`X_{\mathrm{H}}`$ は水素の質量分率、$`m_{\mathrm{H}}`$ は水素原子の質量です。時間尺度は

```math
\tau_{\mathrm{acc}} = \tau_0 \left(\frac{Z_{\mathrm{ref}}}{Z}\right) \left(\frac{100\ \mathrm{cm^{-3}}}{n_{\mathrm{H}}}\right) \left(\frac{50\ \mathrm{K}}{T}\right)^{1/2}
```

です。$`\tau_0`$ は `accretion_timescale_yr`、$`Z`$ は金属の質量分率（絶対値）です。水素密度の扱いと既定の参照金属量 $`Z_{\mathrm{ref}} = 0.02`$ は Asano et al. (2013) に従います。[Asano et al. (2013), §2.3 and Eq. (20)](https://ui.adsabs.harvard.edu/abs/2013EP%26S...65..213A/abstract)

`DustLibLocalParams.growth_mode` に `DUSTLIB_GROWTH_COLD_FRACTION` を指定すると、冷たいガスの割合 $`f_{\mathrm{cold}}`$ を使います。$`f_{\mathrm{cold}}`$ の既定値は 0.1 で、[0, 1] の値を受け付けます。このモードでは $`n_{\mathrm{H}} = 100\ \mathrm{cm^{-3}}`$、$`T = 50\ \mathrm{K}`$ で時間尺度を評価し、成長率に $`f_{\mathrm{cold}}`$ を掛けます。

```math
\tau_{\mathrm{acc}} = \tau_0 \frac{Z_{\mathrm{ref}}}{Z}, \qquad
\dot{M}_{\mathrm{d},i}^{\mathrm{acc}} = f_{\mathrm{cold}} \left(1 - \frac{M_{\mathrm{d},i}}{M_i}\right) \frac{M_{\mathrm{d},i}}{\tau_{\mathrm{acc}}}
```

$`Z`$ は `DustLibAccretionInput.metallicity_over_solar` に元素レイアウトの太陽金属質量分率を掛けて求めます。

どちらの成長設定でも、$`Z_{\mathrm{ref}}`$ は `DustLibLocalParams.accretion_reference_metal_mass_fraction` で上書きできます。値は有限で (0, 1] の範囲でなければなりません。金属量に依存する計算では、有限・非負の金属量を与えます。$`1 - M_{\mathrm{d},i}/M_i`$ は非負に制限します。

金属量に依存しない設定では、利用条件を満たすと設定した固定の時間尺度を使います。時間尺度の API は、ダスト無効時や局所成長のしきい値を満たさないときに `DBL_MAX` を返します。金属量に依存する設定で成長条件を満たし、ガス金属量がゼロの場合は、時間尺度が正の無限大になり成長率はゼロです。

#### 有限ステップの成長量

`DustLibTryElementalAccretionIncrements` は、年単位の有限ステップ $`\Delta t`$ における結合した成長量 $`\Delta_i`$ を返します。全質量、固相質量、増分は設定した元素レイアウトに従い、同じ質量または面密度の単位を使います。入力する全質量と固相質量は非負です。

**難揮発性元素**については、Mg、Si、S、Ca、Fe の陽的 Euler 増分は、それぞれ対応する気相の量で上限を設けます。

```math
\Delta_i = \min\left[\left(1 - \frac{M_{\mathrm{d},i}}{M_i}\right)\frac{M_{\mathrm{d},i}}{\tau_{\mathrm{acc}}}\Delta t,\ M_i - M_{\mathrm{d},i}\right], \qquad i \in \{\mathrm{Mg, Si, S, Ca, Fe}\}
```

**酸素**の要求量は、$`A_j`$ を設定した原子量として

```math
\Delta_{\mathrm{O}} = 16 \sum_{j \in \{\mathrm{Mg, Si, S, Ca, Fe}\}} \frac{\Delta_j}{A_j}
```

です。酸素が足りない場合は、寄与するすべての難揮発性元素の増分に同じ縮小率を掛けます。初期の固相酸素がゼロでも酸素は固相に入れます。

**炭素**は他と独立に、同じ成長時間尺度と次の枯渇因子で成長します。

```math
\max\left(0,\ 1 - \frac{M_{\mathrm{d},\mathrm{C}}}{f_{\mathrm{C,max}}\, M_{\mathrm{C}}}\right)
```

$`f_{\mathrm{C,max}}`$ は `DustLibLocalParams.carbon_max_fraction` で、0 から 1 の間に設定できます。Jenkins (2009) の Table 4 は $`\delta_{\mathrm{C}}(F_*=1) = -0.213`$ dex を与えます。対応する気相の割合は $`10^{\delta_{\mathrm{C}}}`$ なので、既定値は $`f_{\mathrm{C,max}} = 1 - 10^{-0.213} = 0.38764960827522654`$ です。[Jenkins (2009), Table 4](https://ui.adsabs.harvard.edu/abs/2009ApJ...700.1299J/abstract) 炭素量がすでにその上限を超えている場合、成長はゼロです。

物理的に妥当な初期量であれば、有限の増分を固相質量に binary64 で加えても上限を超えません。オプションの診断出力は、元素ロールごとの上限の適用と酸素による縮小を報告します。全質量を超えた量は、時間ステップがゼロでも数えます。

この関数は上限つきの陽的 Euler 増分を返すので、呼び出し側のモデルは既存の時間積分をそのまま使え、同じ状態から増加と減少を評価できます。1 元素の成長率は `DustLibTryElementalAccretionGrowthRate` で求められます。

### 超新星衝撃波による破壊

粒子ごとの SN 破壊にはガスの質量と金属質量分率を渡し、SN 1 回相当あたりの破壊割合を得ます。連続的な SN 破壊率の計算には面密度、面積あたりの SN 率、太陽比の金属量を渡します。

SN 破壊の時間尺度は

```math
\tau_{\mathrm{SN}} = \frac{M_{\mathrm{gas}}}{\epsilon\, m_{\mathrm{swept}}\, R_{\mathrm{SN}}}
```

です（$`\epsilon`$: 破壊効率、$`m_{\mathrm{swept}}`$: SN 1 回あたりの掃引質量、$`R_{\mathrm{SN}}`$: SN 率）。金属量に依存する超新星破壊では、Elemental は局所イベントと連続的な率の両方に Asano et al. (2013) の掃引質量を使います。

```math
\frac{m_{\mathrm{swept}}}{M_\odot} = 1535\, \left(\frac{n_{\mathrm{SN}}}{\mathrm{cm^{-3}}}\right)^{-0.202} \left(\frac{Z}{Z_\odot} + 0.039\right)^{-0.289}
```

$`n_{\mathrm{SN}}`$ は `DustLibLocalParams.sn_ambient_density_cm3` から読みます。既定値は 1.0 で、使用時には正の有限値でなければなりません。

### 恒星放出物中での凝縮

ホストは、重み付け前の AGB 放出物をホストの質量単位で `DustLibTryElementalClassifyAGBEjecta` に渡します。DustEvoLib は設定した原子量で C と O の質量を個数に換算し、ASURA と同じ個数の下限 $`10^{-20}`$ を適用します。C/O 比が 1 より大きければ炭素過剰、それ以外（NaN を含む）は酸素過剰とします。

炭素過剰の AGB 放出物では、Elemental は過剰炭素の質量に炭素の凝縮効率 $`f_{\mathrm{C},s}`$ を掛け、下限ゼロで切ります（$`s`$ は炭素過剰の AGB 星）。

```math
\dot{M}^{\mathrm{cond}}_{\mathrm{C},s} = \max\left[0,\ f_{\mathrm{C},s} \left(\dot{M}^{\mathrm{ej}}_{\mathrm{C},s} - 0.75\, \dot{M}^{\mathrm{ej}}_{\mathrm{O},s}\right)\right]
```

放出物と凝縮量は同じ質量単位です。凝縮 API は有限の符号付き放出物質量を受け付けます。

### 成長モデルの未解決点

- 硫黄は現在、酸素の要求量に寄与しています。観測される硫黄の枯渇は視線ごとに異なり、酸素を含まないグレインで成長するなら酸素収支への寄与は変わります。[Jenkins (2009), §9](https://ui.adsabs.harvard.edu/abs/2009ApJ...700.1299J/abstract)

## Species

### Species の状態と API

呼び出し側は各ガス粒子または円環の `DustLibZhukovska2008State` を保持します。状態配列は `DUSTLIB_ZHUKOVSKA_COMPONENTS`（18成分）です。2008 年版の12成分、CNM シリケート・金属鉄と包有鉄の3成分、収量表を使う場合の SN Ia 由来のシリケート・炭素・SiC の3成分が含まれます。

| 過程 | API |
| --- | --- |
| 降着成長・SN 破壊 | `DustLibTrySpeciesGrow`、`DustLibTrySpeciesDestroy` |
| 組み込みの恒星ダスト供給 | `DustLibTrySpeciesSNYield`、`DustLibTrySpeciesAGBYield`、`DustLibTrySpeciesAGBIntegratedYield` |
| 外部の恒星ダスト収量表 | [`dustlib_stellar_yields.h`](include/dustlib_stellar_yields.h) の読込・補間・積分 API |
| 元素別固相量への換算・元素収支制限 | `DustLibSpeciesProject`、`DustLibSpeciesLimit`、`DustLibSpeciesLimitISM` |

- 成長と元素収支制限に渡す `total` は、元素ごとの気相と固相の合計です。`h` は水素の質量です。円環では水素・各元素・ダスト状態に同じ面密度の単位を使えます。
- SN 破壊には、区間内に配分した超新星数を ISM 質量（M☉）で割った値を渡します。円環では区間の SN 発生数の面密度を ISM 面密度で割ります。
- ダスト無効時も入力を検査します。有効な入力では成長と破壊は状態を変更せず、恒星供給はゼロです。AGB 積分には非 NULL の IMF 関数が必要で、ダスト無効時はその関数を実行しません。

### 恒星ダスト収量表

[公開ヘッダー `dustlib_stellar_yields.h`](include/dustlib_stellar_yields.h) は、ユーザーが選んだ収量表から、ケイ酸塩・炭素ダスト・SiC・金属鉄の質量を返します。ホストは、得られた質量を放出源に対応する Species の成分に加えます。

#### ファイル形式と補間

| 表の種類 | 先頭行の列名 | 各行の収量 |
| --- | --- | --- |
| 初期質量に依存する表（AGB・SN II） | `Z mass_msun silicate carbon sic iron` | 星1個または爆発1回当たりのダスト質量（M☉） |
| 初期質量に依存しない表（OneZoneGCE の SN Ia） | `Z silicate carbon sic iron` | 爆発1回当たりのダスト質量（M☉） |

空白区切りで、空行と `#` から始まるコメントを使えます。`Z` は恒星集団の出生時の金属質量分率、`mass_msun` は前駆星の初期質量（M☉）、`iron` は金属鉄です。種別の収量は線形の質量で与え、行の座標は重複させません。`DustLibTryStellarYield` は両隣の金属量でそれぞれ質量方向に線形補間し、その結果を金属量方向に線形補間します。各方向で格子範囲を外れた場合は、最も近い端点の値を使います。

#### ホストからの呼び出し

1. `DustLibLoadStellarYieldTable` にファイルパスと質量依存性を渡します。読み込んだ表は再利用でき、使用後は `DustLibFreeStellarYieldTable` で解放します。
2. 質量依存表では、ホストが恒星寿命や放出イベントに対応する初期質量区間と IMF を選び、`DustLibTryIntegratedStellarYield` に渡します。戻り値は、形成した恒星質量 1 M☉ 当たりの種別収量です。同じ質量区間と IMF を再利用する場合は `DustLibPrepareIntegratedStellarYield` で各金属量節点の積分値を計算し、`DustLibTryStellarYield` で出生時金属量に応じた値を取り出せます。
3. ホストは、積分収量に恒星集団の形成時質量を掛けます。爆発1回当たりの表には、補間した収量に配分済みの爆発数を掛けます。得られたダスト質量を Species の状態に変換し、`DustLibSpeciesLimit` で実際の放出元素量を上限として適用します。

#### OneZoneGCE の設定例

外部収量表に対応した [OneZoneGCE](https://github.com/babajn/OneZoneGCE) では、Species モードで放出源ごとにファイルを指定できます。パスは計算時の作業ディレクトリから解決するため、別の場所から実行する場合は絶対パスも使えます。

```text
OZDustModel Zhukovska2008
OZDustAGBYieldTable input/dust_yields/aton_wide_z.dat
OZDustSNIIYieldTable input/dust_yields/otaki2026_rot_n0p5.dat
OZDustSNIaYieldTable input/dust_yields/nozawa2011_w7_n0p01.dat
```

表を指定しない放出源には、下記の組み込みの恒星供給処方を使います。AGB と SN II の質量依存表には OneZoneGCE に同梱の拡張版 CELib が必要です。OneZoneGCE は選択した CELib の IMF、恒星寿命、放出イベントと元素イールドを用い、収量表を選ぶ設定とは独立に、星間物質での成長・破壊を設定します。

収量表の出典・適用範囲・変換方法は、対応版の OneZoneGCE の `input/dust_yields/README.md` に記載しています。AGB には COLIBRI や ATON 系の表があり、ATON wide Z には `Z=0.0001`〜`0.04` の8節点を収録しています。SN II の Otaki 系列は前駆星の回転と逆衝撃波の処理条件で選べます。上の例は回転あり・逆衝撃波後の表です。SN Ia の Nozawa W7 A1 は周囲の水素核数密度 `0.01 cm^-3` のケースです。

### Zhukovska et al. (2008)

- 組み込みの恒星供給では、`DustLibTrySpeciesSNYield` は式 (16)–(21) と表5の凝縮効率を用います。
  `DustLibTrySpeciesAGBYield` は付録 A.1 の収量を初期質量と金属質量分率で線形補間します。
  初期質量の適用範囲は 0.8–8 M☉ で、表の端から適用範囲の端までは最寄りの収量を使います。
  金属質量分率も表の端で固定します。`DustLibTrySpeciesAGBIntegratedYield` は、
  呼び出し側から初期質量関数を受け取り、表の質量格子で区間を分けて積分します。
- `DustLibTrySpeciesGrow` は式 (31)、(42)、(45) と、§4.3 の初期凝縮率の近似を使います。
  1 ステップの間は雲から戻る物質の凝縮率を固定し、式 (42) を指数緩和として積分します。
  呼び出し側は各ステップの分子雲の ISM 質量割合（0 から 1）を `cloud_fraction` に渡せます。
  正の時間幅では、割合 0 で交換がゼロ、割合 1 で有限ステップの交換割合が 1 になる極限を使います。
  式 (45) が負の成長を予測する場合は成長をゼロとし、気相元素の残量で増加量を制限します。
  恒星由来のダストも成長の種になり、新たに凝縮した質量は分子雲由来の成分に加えます。
  元素への換算では、恒星由来のシリケートにも §4.3.1 の平均組成を使います。
- `DustLibTrySpeciesDestroy` は式 (24) と表5の寿命を使います。
  既定の参照 ISM 面密度は 9.7 M☉ pc⁻²、SN 率は 1.84 × 10⁻¹¹ pc⁻² yr⁻¹ で、表1のモデル値です。

[Zhukovska et al. (2008)](https://arxiv.org/html/0706.1155) · [AGB 収量表 A.1](https://www.aanda.org/articles/aa/pdf/2008/08/aa7789-07.pdf#page=29)

### 冷たい中性ガスでの成長と金属鉄の包有物

2008 年版のみを使う場合は、成長と破壊の `ism` に `NULL` を渡します。拡張を使う場合は `DustLibSpeciesDefaultISMParams` で既定値を取得し、必要なフラグを設定して渡します。既定では両拡張とも無効です。

- `use_cnm_silicate` は冷たい中性ガス（CNM）で、既存のシリケートに気相の Si などを降着させます。Si を成長率の鍵元素とし、2008 年モデルのシリケート組成に従って各元素の残量で成長を制限します。付着係数は 300 K 以下で 1、300 K を超えると 0 です。クーロン集束を含む有効半径の既定値は 7.7 nm です。[Zhukovska et al. (2016), 式 (5)–(9)・表 2](https://doi.org/10.3847/0004-637X/831/2/147)
- `use_iron_inclusions` は 300 K 未満の CNM で自由な金属鉄を成長させ、有効半径の既定値に 0.038 nm を使います。これはクーロン集束を含む断面積の換算値です。2008 年モデルのシリケート格子内の Fe はそのまま追跡し、2018 年の基準値 70% は金属鉄に対する包有率として適用します。成長・破壊の更新で金属鉄を即時に再配分します。自由な金属鉄はシリケートと同じ超新星衝撃波の生存率を使い、包有鉄は衝撃波による直接の損失を受けません。[Zhukovska et al. (2018), §4.3](https://doi.org/10.3847/1538-4357/aab438)

CNM の質量割合は全 ISM に対する値で、分子雲の割合との和は 1 以下です。CNM の水素核数密度と温度は既定で 30 cm⁻³ と 100 K です。既定の CNM 質量割合 0.2 は円環平均の試算に用いる設定値です。CNM のロジスティック成長式を、ステップ時間にその割合を掛けた有効時間で積分します。成長は分子雲、CNM シリケート、CNM 金属鉄の順に評価し、共通の元素収支を使います。この近似では円環内がよく混合すると仮定し、CNM での個別のガス履歴や包有物の形成・解放の時間尺度は扱いません。

同じ状態の成長・破壊・再開には同じ拡張フラグを使います。分子雲と CNM の局所条件はステップごとに更新できます。包有鉄を含む状態を 2008 年版の破壊処方に渡すと、包有鉄にも破壊が適用されます。

ホストは拡張成分も含めて輸送し、輸送や混合の後で `DustLibSpeciesLimitISM` を使って元素収支を制限します。状態を保存する場合は、保存形式の版、成分数、拡張設定を記録します。

## 熱スパッタリング

`DustLibTryThermalSputteringFraction` は、ガスの質量密度 [g cm⁻³]、ガス温度 [K]、代表的なグレイン半径 [µm]、ステップの長さ [yr] を受け取り、失われる固相質量の割合を返します。どちらのモードでも、ホストが対象とする固相にこの損失割合を適用できます。ガス密度 $`\rho`$、温度 $`T`$、半径 $`a`$ に対して、半径の時間尺度は

```math
\tau_a = 1.7\times10^{8}\ \mathrm{yr} \left(\frac{a}{0.1\ \mu\mathrm{m}}\right) \left(\frac{10^{-27}\ \mathrm{g\,cm^{-3}}}{\rho}\right) \left[1 + \left(\frac{2\times10^{6}\ \mathrm{K}}{T}\right)^{2.5}\right]
```

で、対応する質量の時間尺度は $`\tau_{\mathrm{sp}} = \tau_a / 3`$ です。条件と代表半径を固定したとき、時間 $`\Delta t`$ の間に失われる割合は

```math
\frac{\Delta M_{\mathrm{d},i}}{M_{\mathrm{d},i}} = 1 - \exp\left(-\frac{3\,\Delta t}{\tau_a}\right)
```

です（実装では `-expm1(-3 Δt / τₐ)` で評価します）。[McKinnon et al. (2017), Eqs. (2)–(3)](https://ui.adsabs.harvard.edu/abs/2017MNRAS.468.1505M/abstract)

半径が正であれば、密度、温度、時間のいずれかがゼロのとき損失はゼロです。負または非有限の入力と半径ゼロは `DUSTLIB_INVALID_INPUT` を返します。どのガス条件と時間を使うかは呼び出し側が決め、返された割合を対象の固相質量に適用します。

## ビルド設定と計算の再現

### ビルドオプション

Makefile では `CC`、`AR`、`CPPFLAGS`、`CFLAGS`、`BUILD_DIR` を指定できます。同じ `BUILD_DIR` を使うビルドは一度に1つ実行します。コンパイラのコマンドやフラグを変えるとアーカイブを再ビルドします。

ライブラリは浮動小数点演算の結合順の変更や縮約（FMA 化）を行わずに、ソースの式どおりに評価します。コンパイルとテストのコマンドには、GCC では `-fno-fast-math -ffp-contract=off`、Intel oneAPI では `-fp-model=strict` を付加します。ライブラリのオブジェクトは LTO なしでビルドします。浮動小数点環境は呼び出し側のものをそのまま使います。

コンパイラ間の確認では、まず両モードのテストを実行し、次に Elemental の数値トレースを比較します。

```sh
make check BUILD_DIR=build/gcc CC=gcc
make check BUILD_DIR=build/icx CC=icx
build/gcc/test_dustlib --trace >build/gcc/results.tsv
build/icx/test_dustlib --trace >build/icx/results.tsv
cmp build/gcc/results.tsv build/icx/results.tsv
```

### Baba et al. (2023) の再現

OneZoneGCE の基準モデルと、Dwek–Asano（Elemental）・Zhukovska（Species）の比較ノートブックを実行できます。 [観測表の入手と再現手順](examples/baba2023/README.md)

### 過去の計算の再現

ライブラリ切り出し前の ASURA `8afe6947` と `dust_one_zone` `c5955e5d` に対応する式は、旧版の履歴にあります。再現時は、計算に使ったホスト側のコミットと DustEvoLib の版を組にして使います。 [旧プロファイルを含む版](https://github.com/babajn/DustEvoLib/tree/d63a2028305a939eb15ee989b1c62d800c790cbd)

## 参考文献

実装した処方、ASURA への組み込み、検証に使った論文の NASA ADS 書誌リンクと PDF の取得元を文献一覧にまとめています。PDF は `reference/` にローカル保存します。 [文献一覧](reference/index.tsv)

## ライセンス

MIT License です。詳しくは [LICENSE](LICENSE) を参照してください。
