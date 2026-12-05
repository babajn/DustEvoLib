# Baba et al. (2023) の化学進化とダスト進化の再現

OneZoneGCE で Baba et al. (2023) の基準計算を実行し、化学進化・ダスト進化の図と、Elemental 系および Species 系の比較を再現します。ノートブックと GCE の実行設定は OneZoneGCE から読み、計算にはこの DustEvoLib チェックアウトをリンクします。 [Baba et al. (2023)](https://doi.org/10.1093/mnras/stad3188) · [OneZoneGCE](https://github.com/babajn/OneZoneGCE)

## OneZoneGCE と観測表の入手

1. DustEvoLib のリポジトリルートから OneZoneGCE をクローンします。再現例は既定で `dust-species-mode` にあるコミット `21b0aae` を読みます。通常のクローンでこのコミットを取得でき、ブランチの切り替えは不要です。このコミットには次の3ファイルが揃っています。 [OneZoneGCE の再現用コミット](https://github.com/babajn/OneZoneGCE/tree/21b0aae65d34ee2607cc09db74097bf8f25435a4)

   ```sh
   git clone https://github.com/babajn/OneZoneGCE.git ../OneZoneGCE
   ```

   ```text
   OneZoneGCE/
   ├── Baba2023_reproduction.ipynb
   ├── Baba2023_dust_model_comparison.ipynb
   ├── input/baba2023_dust_model_comparison.npz
   ├── src/
   └── test1_NIa08/
   ```

2. 基準ノートブックが読む整形済みの観測表を、Baba et al. (2023) の責任著者に依頼します。依頼時に、この例の [observations.sha256](observations.sha256) にある35ファイルとその相対パスを示してください。整形済みの観測表には `MDFobs.dat` や複数の原表を結合したファイルも含まれます。論文のデータ公開声明は著者への照会を案内しています。 [論文の Data Availability](https://academic.oup.com/mnras/article/526/4/6088/7324836)

3. 受け取った `obs/` ディレクトリを `--observations` に直接指定できます。配布を受けたファイルが ZIP の場合は、ZIP 内のパスを `obs/MDFobs.dat` などの構成にしたものを指定します。元の観測表を持っている場合は、次のコマンドで必要な表だけを照合・梱包できます。実行時にも同じ照合を行い、欠落や内容の違いがあれば計算前にファイル名を表示します。

   ```sh
   python examples/baba2023/reproduce.py pack-observations \
     --observations /path/to/obs \
     --output /path/to/baba2023-observations.zip
   ```

### CELib の実行時データ

OneZoneGCE の `src/libCELibExtNew/` から CELib をビルドし、`test1_NIa08/` に収録された `InputSNIIYieldModificationN13Ext.dat` と `InputSNIaYieldModificationExt.dat` を実行時に読みます。`CELib/` 以下の寿命表、収量表などの診断出力は各計算の初期化時に生成されるため、別途取得や事前コピーは不要です。 [CELib の論文](https://doi.org/10.3847/1538-3881/153/2/85)

## 実行

DustEvoLib のリポジトリルートから実行します。Python 3.12 で動作を確認しました。`main` と `all` には GNU Make、GCC、gfortran、GSL、C インターフェース付き PGPLOT、libpng、zlib が必要です。GSL や PGPLOT が標準の検索パスにない場合は `--gsl-root` と `--pgplot-root` にインストール先を指定します。PGPLOT のフォントが別の場所にある場合は環境変数 `PGPLOT_DIR` に `grfont.dat` のあるディレクトリを指定します。

```sh
python -m pip install -r examples/baba2023/requirements.txt
python examples/baba2023/reproduce.py run \
  --onezone ../OneZoneGCE \
  --onezone-revision 21b0aae65d34ee2607cc09db74097bf8f25435a4 \
  --observations /path/to/baba2023-observations.zip \
  --output build/baba2023-main \
  --check
```

| モード | 実行内容 |
| --- | --- |
| `--mode main`（既定） | 2冊を実行。基準計算の Dwek–Asano（Elemental）を比較にも使い、H₂ 連動の Zhukovska 2008 と Zhukovska 2008 + 2016 + 2018（Species）を同じ化学進化条件で再計算します。比較ノートブックの主比較以外の各図は既存の NPZ から再描画します。 |
| `--mode cached` | 比較ノートブックのみを実行し、全図表を既存の NPZ から再描画します。観測表 ZIP と C ビルド環境は不要です。 |
| `--mode all` | 2冊を実行。主比較に加え、固定分子雲分率での5ケース比較、CNM・包有鉄および CO の感度分析、H₂ 連動との対比較も再計算します。観測参照値と感度分析の分率格子は NPZ から読みます。現行の格子では重複を除いて43ケースあり、生出力の保存におよそ15 GB を見込みます。 |

改訂版の比較ノートブックは、H₂ 連動の2ケースについて円盤のダスト対金属比、生成源別の質量割合、ダスト種別の組成の時間変化を `species_dust_history.png` と `species_dust_history.csv` に出力します。`main` と `all` では OneZoneGCE が生成する `zhukovska2008_dust.tsv` を読み、`cached` では改訂版に対応する NPZ を読みます。

`--output` には新しいディレクトリを指定します。`--jobs N` で基準計算後の独立したケースを並列実行できます。OneZoneGCE の C ソース、基準パラメータ、ノートブック、NPZ はすべて `--onezone-revision` で選んだ同じコミットから読みます。省略時は `21b0aae`、現在のチェックアウトのコミットを使う場合は `--onezone-revision HEAD` を指定します。指定したコミットから `notebooks/` のノートブックを探し、旧版ではルートのノートブックを読みます。入力ハッシュ、実行設定、両リポジトリのコミットは `provenance.json` に記録します。

`main` と `all` に `--check` を付けると、再計算から得た比較 CSV 一式を、同じノートブックで NPZ から作った CSV と照合します。既定はバイト単位の一致です。コンパイラによる丸め差を許容する場合は `--check-rtol` と `--check-atol` で相対・絶対許容誤差を指定できます。許容誤差を指定した場合も、CSV のファイル名、列、行順、文字列の値を照合します。参照 CSV は `figures/cached_reference/` に保存され、照合に成功した場合は件数と許容誤差が `provenance.json` に記録されます。

実行済みノートブックは出力先の直下に保存されます。比較の図と CSV は `figures/dust_model_comparison/`、基準モデルの図と C 計算ログは `test1_NIa08/SFR*/`、追加ケースのログと生出力は `runs/` で確認できます。
