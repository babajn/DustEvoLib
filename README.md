# DustEvoLib

DustEvoLib は、星間ダストの進化を計算する C99 のスタンドアロンライブラリです。次の 4 つの過程を扱います。ASURA `8afe6947db51c49fcabd562813521967f19c2a10` と `dust_one_zone` `c5955e5de2b2ab92e8c9d1918a217bc1790b309f` のレガシーモデルも再現します。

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

`DustLibRunParams` をゼロ初期化し、プロファイルを選びます。続いて、ホストの元素数、元素ロールからインデックスへの対応、原子量、太陽金属量を与えます。必要に応じて局所モデルのパラメータ（`DustLibLocalParams`）を上書きしたり、ダストを無効にしたりできます。`DustLibInitialize` は必要な入力をコピーします。生成されたモデルとその元素特性テーブルは読み取り専用です。使い終わったら `DustLibFree` を呼びます。

プロファイルは 3 種類です。

- `DUSTLIB_STANDARD`: 標準モデル。以下の各節は主にこのプロファイルについて説明します。
- `DUSTLIB_ASURA_LEGACY`: ASURA のレガシーモデル。
- `DUSTLIB_ONE_ZONE_LEGACY`: `dust_one_zone` のレガシーモデル。

### 呼び出しの約束事

- 各計算はステータスを返し、成功したときだけ出力を書き込みます。
- 時間尺度は、過程が働かない場合に `DBL_MAX`、率がゼロになる場合に正の無限大を返すことがあります。
- 有限の値であれば、符号付きの放出物質量、固相質量、金属量も、レガシーの式が扱える範囲で受け付けます。
- 局所プロファイルは生の金属量を受け取り、SN 1 回相当あたりの割合を返します。one-zone 用の呼び出しは太陽比の金属量を受け取り、連続的な成長率と破壊率を返します。
- 放出物の重み付け、SN イベントの統計、時間積分は呼び出し側の責任です。

## 物理過程

### 支配方程式

DustEvoLib は元素ごとに固相（ダスト）の質量を追います。元素 $`i`$ の全質量（気相＋固相）を $`M_i`$、そのうち固相の質量を $`M_{\mathrm{d},i}`$ とすると、ダストの質量は次の式に従って変化します。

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

ライブラリは各項を個別に返すだけで、この式の時間積分、放出物の重み付け、星形成による消費は呼び出し側が担います。局所プロファイル（粒子ごとの計算）では、SN 破壊を連続的な率ではなく SN 1 回相当あたりの破壊割合として返します。冷たいガスの割合を使うモードでは、降着成長の項にその割合が掛かります。以下では各項を順に説明します。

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

どちらの標準モードでも、$`Z_{\mathrm{ref}}`$ は `DustLibLocalParams.accretion_reference_metal_mass_fraction` で上書きできます。値は有限で (0, 1] の範囲でなければなりません。ガス金属量がゼロの場合、他の条件を満たす計算は無限大の時間尺度とゼロの成長を返します。これらのモードでは、負または非有限の金属量は不正な入力です。$`1 - M_{\mathrm{d},i}/M_i`$ は非負に制限します。

金属量に依存しないモデルでは、しきい値を適用したあと、設定した固定の時間尺度を使います。ASURA レガシープロファイルは局所時間尺度に設定された太陽質量分率を使います。one-zone レガシープロファイルは $`\tau_{\mathrm{acc}} = 2.0\times10^{7}\ \mathrm{yr}\,/\,(Z/Z_\odot)`$ のままで、成長率に係数 0.1 を掛けます。

#### 有限ステップの成長量

`DustLibTryAccretionIncrements` は、標準プロファイルで年単位の有限ステップ $`\Delta t`$ における結合した成長量 $`\Delta_i`$ を返します。全質量、固相質量、増分は設定した元素レイアウトに従い、同じ質量単位を使います。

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

この関数は上限つきの陽的 Euler 増分を返すので、呼び出し側のモデルは既存の時間積分をそのまま使え、同じ状態から増加と減少を評価できます。レガシープロファイルと従来のスカラーの成長計算は、元のスカラー用エントリポイントを使います。

### 超新星衝撃波による破壊

SN 破壊の時間尺度は

```math
\tau_{\mathrm{SN}} = \frac{M_{\mathrm{gas}}}{\epsilon\, m_{\mathrm{swept}}\, R_{\mathrm{SN}}}
```

です（$`\epsilon`$: 破壊効率、$`m_{\mathrm{swept}}`$: SN 1 回あたりの掃引質量、$`R_{\mathrm{SN}}`$: SN 率）。金属量に依存する超新星破壊では、`DUSTLIB_STANDARD` は局所イベントと連続的な率の両方に Asano et al. (2013) の掃引質量を使います。

```math
\frac{m_{\mathrm{swept}}}{M_\odot} = 1535\, \left(\frac{n_{\mathrm{SN}}}{\mathrm{cm^{-3}}}\right)^{-0.202} \left(\frac{Z}{Z_\odot} + 0.039\right)^{-0.289}
```

標準プロファイルは $`n_{\mathrm{SN}}`$ を `DustLibLocalParams.sn_ambient_density_cm3` から読みます。既定値は 1.0 で、使用時には正の有限値でなければなりません。one-zone レガシーモデルは同じ式を固定密度 $`n_{\mathrm{SN}} = 1.0`$、$`\epsilon = 0.1`$ で使います。ASURA レガシーモデルは定数項が 0.039 ではなく 0.39 の式のままです。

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
- Baba2023 の計算では、鉄の枯渇が Jenkins の比較より弱いままです。全元素で共通の降着時間尺度を使っていることが一因の可能性があります。降着時間尺度の影響と、恒星からの鉄の注入や超新星破壊の影響を切り分ける必要があります。

## 参考文献

ローカルの `reference/` ディレクトリに、実装した処方、ASURA への組み込み、検証に使った文献の索引と PDF があります。このディレクトリは Git の管理対象外です。
