# 改訂稿に渡す Figure 2 と計算コスト図の最終確認(2026-12-22)

Bioinformatics BIOINF-2026-2613 の改訂稿に渡す、このリポジトリの図表と数値の確認記録です。

- **Figure 2a–c は現状のまま採用します。** 図もコードも変更していません。
- **計算コスト図は v1.3.1 の版(`plot/Figures/revision/FigR4_cost`)を採用します。** 更新済みで、再生成していません。
- 新しいシミュレーション、fit、性能計測は行っていません。既存の表と中間ファイルから検算しました。
- 「Figure R4」はこのリポジトリの中での名前です。投稿用の図番号は原稿側で決めてください。

## 1. 結論

1. Figure 2 の表は 880 行が一意で欠損なく、2b と 2c の値は作図コードと別の集計で再現できました。kNN 精度は 80 条件すべてでスコアから別の実装で再計算し、表と一致しました。
2. 計算コスト図の入力は、正式な計測(コンテナ、guidedPLS 1.3.1)の 48 回だけから作られています。旧計測や参考計測は混ざっていません。
3. 検算の途中で、原稿の書き方に関わる事実が 3 つ分かりました(6 章)。図の数値は変わりません。
   - 査読対応の 680 入力のうち、数値的に別のデータは 640 組です。
   - PDF の図では "guided-PLS" のハイフンがマイナス記号で出力されています。
   - PDF にフォントが埋め込まれていません。

## 2. 入力と出典

| 項目 | 内容 |
|---|---|
| リポジトリ | `chiba-ai-med/guidedPLS-experiments-sim` |
| 開始時の commit | `3cca591dd6849e93d00f25244bb8f99f72d89bcf`(`main`、`origin/main` と同じ。作業ツリーに未 commit の変更なし) |
| Figure 2 の表 | `plot/Figures/supplementary/Fig2_summary_table.csv`(880 行) |
| Figure 2 の中間ファイル | `output/sim/`(入力 20 組)、`output/analysis/`(paired PLS のスコア)、`output/v131/fig2/`(guided-PLS のスコアと評価値)。Git 管理外 |
| 計算コストの計測 | `plot/Figures/v131_migration/cost_runs.tsv`(1 回ごとの値、48 行) |
| 計算コスト図の入力 | `plot/Figures/revision/tables/cost_summary.tsv`(16 行) |
| 査読対応の一覧 | `plot/Figures/revision/tables/manifest_datasets.tsv`、`manifest_design.tsv`、`plot/Figures/v131_migration/revision_counts.tsv` |
| 査読対応の入力 | `output/revision/*/sim/*/sim.rds`(680 個)。Git 管理外 |

## 3. 再計算と再利用の範囲、実行環境

| 区分 | 内容 |
|---|---|
| 今回再計算したもの | なし(fit、評価、計測、作図のいずれも実行していません) |
| 今回新しく作ったもの | 検算スクリプト `src/final/`、検算結果の小さな表 `plot/Figures/final_revision_v131/`、本書 |
| 再利用したもの | 2026-12-22 の v1.3.1 への移行で作った図表と中間ファイルすべて(`docs/v131_migration.md`) |
| 変更していないもの | `plot/Figures/main/`、`plot/Figures/revision/`、`plot/Figures/archive_*`、`plot/Figures/v131_migration/`、`src/revision/common.R`、`methods.R`、ワークフロー |

- 検算は conda 環境 `r-guidedpls` の R 4.5.1(OpenBLAS 0.3.30)で行いました。base R だけを使い、guidedPLS は読み込んでいません。PDF の文字は poppler 22.02.0 の `pdftotext` と `pdffonts` で読みました。
- 図の元になった fit の環境は、各 fit の実行記録から確認しました。Figure 2 の guided-PLS 60 fit はすべて guidedPLS 1.3.1、`solver = "qr"`、読込先はコンテナ `ghcr.io/rikenbit/guidedpls:e6c1678` の `/usr/local/lib/R/site-library/guidedPLS`、R 4.7.0、OpenBLAS 0.3.32、`OPENBLAS_NUM_THREADS=1` です。
- 計算コストの 48 回も同じコンテナ、guidedPLS 1.3.1 です。
- 旧出力 6,537 ファイルのチェックサムは、作業後も一致しています。

## 4. 再現コマンド

```bash
export PATH=<conda>/envs/r-guidedpls/bin:$PATH
bash src/final/run_checks.sh            # 出力先の既定は plot/Figures/final_revision_v131
```

- 所要時間は約 2 分です。fit はしません。
- `output/` の中間ファイルが無い環境では、それを使う確認が `SKIPPED` と記録されます。公開している表だけを使う確認は実行されます。
- 図を作り直す場合のコマンドは `docs/v131_migration.md` の 7 章にあります。今回は実行していません。

| スクリプト | 内容 |
|---|---|
| `src/final/check_helpers.R` | 表の検査、平均と標本 SD、重心距離、総当たりの kNN、計測表の検査 |
| `src/final/test_checks.R` | 上の関数のテスト(答えの分かっている小さなデータ、26 項目) |
| `src/final/check_fig2.R` | Figure 2 の検算(表 → スコア → kNN → 集計 → 2a → 図の文字) |
| `src/final/check_datasets.R` | 入力データと fit の数え方、seed と入力の再利用 |
| `src/final/check_cost.R` | 計算コスト図の検算 |

## 5. テストと検算の結果

### 5.1 テスト(`tests.tsv`)

26 項目すべて合格です。誤った処理で落ちることを確かめている項目の例:

- 重複行、seed の欠落、欠損値、想定外の seed を検出する。行数が合っていても、1 行欠落と 1 行重複の組み合わせを見逃さない。
- 標本 SD(n − 1 で割る)が母 SD、95% 信頼区間の半幅、ノイズ水準別の SD と区別される。
- 重心距離は指定した 2 成分だけで計算され、4 成分の値と区別される。X1 と X2 に共通の符号反転では変わらない。
- 計測表に別の環境の行、2 回しかないセル、重複行、手法の欠落があれば検出する。
- 時間比は丸める前の平均どうしの比で、丸めた値の比や、反復ごとの比の平均と区別される。

最初の実行では 2 項目が不合格でした。どちらも検算側の誤りで、表や図の問題ではありません。

- 重複行のテストで、期待するキーを取り違えていました。
- 照合用の概数との比較で、平均がちょうど 0.2795 のような境目の値を不一致と判定していました。境目を含む判定に直しました。

実表を壊した場合に検算が落ちることも確かめました(コピーで実施、結果は残していません)。

| 壊し方 | 結果 |
|---|---|
| Figure 2 の表から 1 行削除 | 不合格 |
| 1 行重複 | 不合格 |
| noise 0.6 の seed 3 を削除 | 不合格 |
| random の kNN 平均に 0.05 を加算 | 不合格 |
| 計測表に参考計測(native)の 3 行を混入 | 不合格 |
| full SVD の時間を旧値の 69 秒に置換 | 不合格 |
| 図の入力として旧版(v1.2.1)の表を指定 | 不合格 |

### 5.2 Figure 2(`fig2_checks.tsv`、21 項目すべて合格、スキップなし)

| 段階 | 確認 | 結果 |
|---|---|---|
| 表 | 条件 4 × noise 4 × seed 5 × 指標 11 = 880 行が一意で欠損なし | 問題 0 件 |
| 表 | 公開の表と作図の入力(`metrics.csv`)が同じ値 | 880 行、差 0 |
| 表 | `knn_acc_mean` は 2 方向の平均 | 最大の差 1e-16 |
| スコア | 80 条件が 500 × 4、5 クラス、有限 | 合格 |
| スコア | guided-PLS の 60 fit は guidedPLS 1.3.1、`solver = "qr"` | 合格 |
| 評価値 | kNN 精度(k = 5)をスコアから総当たりの距離で再計算 | 80 条件 × 3 値、最大の差 1e-16 |
| 集計 | 2b の各棒は 20 値、2c の各点は 5 値 | 合格 |
| 2a | 代表例は noise 0.8、seed 1。5 クラス、4 成分のうち LV1–LV2 | 合格 |
| 2a | 図中の重心距離は表示 2 成分での値 | 図 0.15 / 0.17 / 0.34 / 0.98、計算値 0.1504 / 0.1682 / 0.3382 / 0.9765 |
| 図の文字 | パネルと凡例が図の並び順、軸ラベルあり | 合格 |

- ARI と NMI は k-means を使うので別実装での再計算はしていません。v1.3.1 への移行時に、旧スコアから復元した評価値と保存値の一致(6e-16 以内)を確認済みです。
- 2a の重心距離を 4 成分すべてで計算すると 0.17 / 0.27 / 0.52 / 1.29 です。図中の値はこれとは別で、表示している平面での距離です。
- 2a の向きが 12/09 版と違うのは成分の符号反転だけです(correct と random で 4 成分中 3 成分、partial は 0)。X1 と X2 で符号が食い違った成分はありません。

### 5.3 データセットと fit の数(`datasets_checks.tsv`、17 項目すべて合格、スキップなし)

結果は 6.1 にまとめています。

### 5.4 計算コスト図(`cost_checks.tsv`、13 項目すべて合格、注記 2 件、スキップなし)

| 確認 | 結果 |
|---|---|
| 計測表は 4 手法 × 4 サイズ × 3 回 = 48 行、欠落・重複なし、実行環境は 1 種類 | 問題 0 件(guidedPLS 1.3.1、R 4.7.0、BLAS 1 スレッド) |
| 条件は N = 500 + 500、K = 5、k = 4、p2 = 0.8 × p1 | 合格 |
| CPU 時間 / 経過時間 | 0.92–1.05(1 スレッド) |
| 参考計測(native)と行を共有しない | 合格(正式 R 4.7.0、参考 R 4.5.1) |
| 図の入力 16 行は、1 回ごとの値から計算した平均・SD と一致 | 相対差 3e-15 以下 |
| 図の入力は guidedPLS 1.3.1 の計測だけ | 合格 |
| 旧計測(v1.2.1)の表と値が重ならない | 合格 |
| 計測した fit のスコアは full SVD と一致(thin QR、irlba) | 24 比較、最大の差 7.5e-14、許容超過 0 |
| PDF に 4 系列の凡例、軸ラベルと単位、4 サイズの目盛りがある | 合格 |
| PDF に旧版の系列名がない | 合格 |

## 6. 検算で分かったこと

### 6.1 データセットの数え方

**Figure 2**

| 項目 | 数 | 内訳 |
|---|---|---|
| ノイズ水準 × seed の組 | 20 | ノイズ SD 0.2 / 0.4 / 0.6 / 0.8 × seed 1–5。組ごとに、対応のないデータ(X1, X2)と対応のあるデータが 1 つずつ |
| seed の種類 | 5 | 同じ 5 つの seed を全ノイズ水準で使用 |
| guided-PLS の fit | 60 | 20 データ × メタデータ 3 条件(correct、partial、random) |
| paired PLS の fit | 20 | 対応のあるデータ 20 個 |

- 同じ seed の 4 ノイズ水準は、潜在変数、真のラベル、partial のラベルが同一です。違うのは観測ノイズの大きさだけです。2b の 20 値は独立な 20 回の反復ではなく、5 seed × 4 ノイズ水準です。
- paired PLS のデータは、対応のないデータとは別に生成した 500 サンプルです(同じ seed、同じクラス中心)。

**メタデータの条件**(`fig2_metadata_mislabel_rates.tsv`、実装は `src/simulate_data.R`)

| 条件 | 規則 | 真のラベルと違う割合(実測) |
|---|---|---|
| correct | 真のラベル | 0 |
| partial | モダリティごとに独立に、500 サンプルから 250 個を無作為に選び、それぞれを残りの 4 クラスのどれかに一様に付け替える。クラスサイズは保たれない | ちょうど 0.50(40 個のラベル集合すべて) |
| random | モダリティごとにラベルを並べ替える。クラスサイズは保たれる | 0.78–0.83(平均 0.806) |

**査読対応の実験**(`datasets_overview.tsv`、`revision_input_reuse.tsv`)

| 実験 | 入力 | 内訳 | 1 入力あたりのメタデータの変種 | fit(3 手法) |
|---|---|---|---|---|
| A1 `gran_fixed` | 60 | 3 ノイズ水準 × 20 seed | 4(同じ X1、X2 に粒度 K = 3 / 5 / 10 / 20 のラベル) | 720 |
| A2 `gran_matched` | 240 | 4 カテゴリ数 × 3 ノイズ水準 × 20 seed | 1 | 720 |
| B/C `imbalance` | 300 | 5 クラスサイズ分布 × 3 ノイズ水準 × 20 seed | 1 | 900 |
| D `corruption` | 80 | 4 ノイズ水準 × 20 seed | 12(correct、partial、random、誤ラベル率 0.00–0.80 の 9 段階) | 2,880 |
| 計 | 680 | | | 5,220 |

入力と seed の再利用:

- **seed は 1–20 の 20 種類だけです。** 34 通りのシナリオ × ノイズ水準のすべてで同じ番号を使っています。各条件の反復数は 20 で、680 ではありません。
- **数値的に別のデータは 640 組です。** D のノイズ 0.4 と 0.8(40 入力)は、B/C の balanced の同じノイズ・同じ seed の入力と、X1 も X2 も同じです(差は 5e-15 以下。D は CSV を経由するための丸め)。2 つの生成スクリプトが同じ乱数列を同じ順に使うためです。
- B/C の「同じ並び」と「逆順」は、同じノイズ・同じ seed で X1 が完全に同一です(120 組)。X2 は別です。
- D の seed 1–5(20 入力)は Figure 2 の 20 データと完全に同一です(X1、X2、partial のラベル)。
- D の変種 `frac0.00` のラベルは `correct` と同一です。同じ入力・同じラベルの fit が 240 あり、評価値も全行で同じです。
- D の `partial` と `frac0.50` はどちらも誤ラベル率 50% ですが、別の乱数による別のラベルです。

これらは各実験の中での比較には影響しません。影響するのは数の書き方だけです。原稿では「680 個の独立なデータセット」とは書けません。いずれもシミュレーションの反復で、生物学的な反復ではありません。

### 6.2 PDF の図の体裁

- **ハイフン**:R の `pdf()` はハイフンをマイナス記号(U+2212)として出力します。`FigR4_cost.pdf` の凡例は "guided−PLS" と少し長い横棒になっています。`FigR1_granularity.pdf` でも同じです。PNG は通常のハイフンです。Figure 2 の PDF には該当する文字がありません。
- **フォント**:Figure 2 と Figure R4 の PDF は Helvetica を埋め込んでいません(R の `pdf()` の既定)。投稿規定が埋め込みを求める場合は、`cairo_pdf` で出力し直すか、PNG を使う必要があります。

どちらも図の作り直しになるので、今回は変更していません。

## 7. 採用する図とファイル

| 原稿での図 | ファイル(`plot/Figures/`) | 形式 | 状態 |
|---|---|---|---|
| Figure 2a | `main/Fig2A_latent_scatter`、凡例 `main/Fig2A_legend` | PDF、PNG(200 dpi、5600 × 1800) | 現状のまま |
| Figure 2b | `main/Fig2B_metric_bars`、凡例 `main/Fig2_legend_methods` | PDF、PNG(200 dpi、4800 × 1800) | 現状のまま |
| Figure 2c | `main/Fig2C_noise_sweep`、凡例は 2b と共通 | PDF、PNG(200 dpi、2800 × 1800) | 現状のまま |
| 計算コスト図(リポジトリ内の名前は Figure R4。投稿用の番号は未定) | `revision/FigR4_cost` | PDF、PNG(300 dpi、2244 × 1122) | v1.3.1 の版 |

- Figure 2 の図は背景が透明で、パネル記号 a–c と凡例は図のファイルに入っていません(凡例は別ファイル、記号は原稿側で付ける構成のまま)。計算コスト図は背景が白で、パネル記号 a、b と凡例が入っています。
- 図の数値:`plot/Figures/final_revision_v131/` の `fig2a_representative.tsv`、`fig2b_bars.tsv`、`fig2c_points.tsv`、`cost_figure_values.tsv`、`cost_svd_vs_qr.tsv`(丸めていない値)。
- 使わない版:`archive_pre_v131/`(12/09 版。計算コスト図は v1.2.1 の計測)、`archive_fig2_k5/`(5 成分の Figure 2)、`archive_guided_cca/`。いずれも保存用で、変更していません。
- `v131_migration/cost_runs_native_reference.tsv`(conda 環境の R での参考計測)と `revision/tables/cost_summary_v1.2.1_reference.tsv`(旧計測)は、図にも本文の数値にも使いません。

## 8. 採用する数値

### 8.1 Figure 2b(4 ノイズ水準 × 5 seed の 20 値、平均 ± 標本 SD)

| 手法 | ARI(X1) | NMI(X1) | kNN 精度(双方向の平均) |
|---|---|---|---|
| Paired PLS | 0.918 ± 0.112 | 0.926 ± 0.094 | 0.965 ± 0.046 |
| guided-PLS、correct | 0.977 ± 0.027 | 0.972 ± 0.032 | 0.986 ± 0.016 |
| guided-PLS、partial | 0.827 ± 0.181 | 0.839 ± 0.164 | 0.903 ± 0.096 |
| guided-PLS、random | 0.523 ± 0.351 | 0.554 ± 0.337 | 0.280 ± 0.142 |

- ARI と NMI は、X1 のスコアの k-means(K = 5、`nstart = 20`)と真のクラスの一致度です。モダリティ間の対応は測りません。
- 平均 + SD が 1 を超える棒が 8 本あります(最大は Paired PLS の ARI で 1.030)。個々の値はすべて 1 以下です。図は誤差棒を切らずに描いています。
- SD は 95% 信頼区間ではありません。ノイズ水準の効果と seed のばらつきの両方を含みます。

### 8.2 Figure 2c(ノイズ水準ごと、5 seed の平均 ± 標本 SD、kNN 精度)

| 手法 | noise 0.2 | 0.4 | 0.6 | 0.8 | 0.8 での SD |
|---|---|---|---|---|---|
| Paired PLS | 1.000 | 0.995 | 0.963 | 0.902 | 0.046 |
| guided-PLS、correct | 0.999 | 0.994 | 0.984 | 0.969 | 0.018 |
| guided-PLS、partial | 0.991 | 0.951 | 0.877 | 0.793 | 0.095 |
| guided-PLS、random | 0.333 | 0.302 | 0.249 | 0.234 | 0.100 |

チャンスレベルは 1/5 = 0.20 です。

### 8.3 計算コスト(N = 500 + 500、K = 5、k = 4、1 スレッド、3 回の平均)

| 特徴量数(p1 + p2) | full SVD | thin QR(既定) | 切断 SVD(irlba) | Aggregated PCA | 時間比 SVD / QR |
|---|---|---|---|---|---|
| 900 | 0.0747 s | 0.0433 s | 0.0520 s | 0.0080 s | 1.72 |
| 1,800 | 0.434 s | 0.0607 s | 0.0910 s | 0.0117 s | 7.16 |
| 3,600 | 2.75 s | 0.186 s | 0.425 s | 0.0200 s | 14.8 |
| 7,200 | 23.83 s | 0.364 s | 1.09 s | 0.0353 s | 65.5 |

| 特徴量数 | ピーク RSS:full SVD | thin QR | 変化率 | 切断 SVD | Aggregated PCA |
|---|---|---|---|---|---|
| 900 | 183.6 MB | 182.9 MB | −0.4% | 183.0 MB | 153.7 MB |
| 1,800 | 192.2 MB | 192.5 MB | +0.2% | 190.9 MB | 162.9 MB |
| 3,600 | 279.1 MB | 210.6 MB | −24.6% | 234.1 MB | 176.7 MB |
| 7,200 | 642.3 MB | 278.8 MB | −56.6% | 375.8 MB | 197.1 MB |

- **65.5 倍の意味**:guidedPLS 1.3.1 の中で、同じ入力・同じコンテナ・1 スレッドで測った、fit だけの時間の比(23.831 秒 / 0.364 秒)です。データの読み込み、評価、作図を含む全工程の比ではありません。旧版(v1.2.x)全体との比でもありません。
- 時間は fit 1 回の経過時間で、R の起動、パッケージの読み込み、データ生成を含みません。
- ピーク RSS はプロセス全体の値で、fit の前に確保した入力データと R 本体を含みます(7,200 特徴量で fit 前に 189 MB)。
- 反復間の SD は、full SVD の 7,200 特徴量で 0.23 秒、thin QR は全サイズで 0.006 秒以下です。

## 9. 旧値 → 新値と理由

| 対象 | 旧値(12/09 版) | 新値(採用) | 理由 |
|---|---|---|---|
| Figure 2b、2c の数値 | — | 変更なし | 評価値の差は 3.2e-14 以下。図は画素単位で同一 |
| Figure 2a | 12/09 版の向き | 成分の符号が反転した向き | v1.3.1 の thin QR と BLAS の版で符号が変わる。クラスの配置、重心距離は同じ |
| 計算コスト:guided-PLS の既定の解法、7,200 特徴量 | full SVD、69 秒、712 MB | thin QR、0.364 秒、279 MB | 既定の解法が変わった(v1.3.x)。結果は同じ厳密解 |
| 同:full SVD、7,200 特徴量 | 69 秒、712 MB | 23.83 秒、642 MB | 測り直し。12/08 は他の計算と並走していた。版の違いによる差とは言えない |
| 同:切断 SVD、7,200 特徴量 | 1.7 秒、357 MB | 1.09 秒、376 MB | 測り直し(同上) |
| 同:Aggregated PCA、7,200 特徴量 | 0.19 秒、225 MB | 0.035 秒、197 MB | 実験側の実装からパッケージの `aggrPCA()` に変更、測り直し |
| 計算コスト図の系列 | full SVD(既定)、切断 SVD、Aggregated PCA | thin QR(既定)、full SVD、切断 SVD、Aggregated PCA | 上と同じ |
| 「切断 SVD を使えば 7,200 特徴量で 1.7 秒」 | 12/09 版の結論 | 「既定の設定で 0.36 秒」 | 既定の解法が変わった |

旧計測と新計測は別の日、別の負荷で測っているので、旧 69 秒と新 0.364 秒の比を高速化の倍率として書くことはできません。

## 10. 英文の差し替え案

影響する箇所だけです。数値は 8 章の値を、書かれた桁に丸めています。

### 10.1 Figure 2 のキャプションへの追記

> **(a)** Latent scores of one representative data set (noise SD 0.8, seed 1; five classes, 500 samples per modality). The first two of the four latent variables are shown. Circles, X1; triangles, X2; large symbols, class centroids; arrows join the X1 and X2 centroids of the same class. The value in each panel is the mean centroid distance in the displayed plane. Axis orientation is arbitrary because the sign of each latent variable is not identified. **(b)** Mean ± sample SD over 20 simulated data sets (four noise levels × five seeds). ARI and NMI compare k-means clusters of the X1 scores with the true classes and therefore describe within-modality class structure; kNN accuracy is the mean of the two directions of cross-modal label transfer (k = 5) and describes cross-modal alignment. **(c)** kNN accuracy at each noise level (mean ± sample SD over five seeds). Error bars are SDs, not confidence intervals. Paired PLS is a reference method that uses sample correspondence and no metadata.

### 10.2 Methods:シミュレーションとメタデータの条件

> For each of four noise levels (SD 0.2, 0.4, 0.6 and 0.8) and five random seeds, we simulated one unpaired data set (500 samples per modality, five classes of 100 samples, 500 and 400 features) and one paired data set of the same size, giving 20 noise–seed combinations. Data sets with the same seed share class centres, latent variables and labels and differ only in the noise SD. Guided-PLS was fitted with four latent variables (the number of classes minus one) under three metadata conditions, for 60 fits in total: the true labels (correct); labels in which, independently in each modality, 250 of the 500 samples were chosen at random and each was reassigned to one of the other four classes with equal probability (partial; 50% mislabelled, class sizes not preserved); and labels permuted within each modality (random; class sizes preserved, about 80% of samples mislabelled). Two-block PLS on the paired data was included as a reference that uses sample correspondence instead of metadata.

### 10.3 Results:Figure 2

> With correct metadata, guided-PLS reached a cross-modal kNN accuracy of 0.986 averaged over the four noise levels and 0.969 at the highest noise level (Fig. 2b, c). With 50% of the labels reassigned, accuracy was 0.903 on average and 0.793 at the highest noise level, and with permuted labels it fell to 0.280 and 0.234, close to the chance level of 0.2. Paired PLS, which uses sample correspondence but no class labels, reached 0.965 and 0.902.

### 10.4 Methods:計算コスト

> Fit time and peak resident set size were measured with guidedPLS 1.3.1 on simulated data (500 samples per modality, five classes, four latent variables, noise SD 0.8) with 900, 1,800, 3,600 and 7,200 features in total. Each combination of method, size and seed (three seeds) was run in a separate R process with a single BLAS thread, one process at a time. Times are for the model fit only and exclude data generation and package loading.

### 10.5 Results:計算コスト

> With the default solver (thin QR), fitting took 0.36 s at 7,200 features, compared with 23.8 s for a full SVD of the cross-association matrix in the same package version under the same conditions (65-fold), and peak memory was 279 MB compared with 642 MB. At 900 features the two solvers differed by a factor of 1.7 in time and not in memory. Truncated SVD took 1.09 s and metadata-aggregated PCA 0.035 s at 7,200 features.

### 10.6 Response to Reviewers 用のメモ(実装更新の経緯)

本文には書かず、回答書で必要なら使う内容です。

> The cost figure was re-measured after the package was updated to version 1.3.1, in which the default solver is a thin QR decomposition that does not form the p1 × p2 cross-association matrix. The scores agree with those of the earlier full-SVD implementation to within 3.2 × 10⁻¹² after sign alignment, and all clustering and label-transfer metrics in the simulations are unchanged. The speed-up we report (65-fold at 7,200 features) compares the two solvers within version 1.3.1 on the same input; it is not a comparison with the earlier version or of the whole analysis.

> The simulations for the revision use 680 input data sets (60, 240, 300 and 80 in the four experiments) and 5,220 fits. The same 20 seeds are used in every scenario, so each condition has 20 replicates. Forty inputs of the metadata-quality experiment coincide with the balanced scenario of the class-imbalance experiment at the same noise level and seed, so 640 of the 680 inputs are numerically distinct.

## 11. 未解決点

- **PDF のハイフンとフォント**(6.2):投稿規定に合わせるかどうかの判断が必要です。直す場合は図の作り直しになります。
- **データセット数の書き方**(6.1):原稿や回答書で 680 を「独立な」データセットと書いている箇所があれば、直す必要があります。
- **投稿用の図番号**:計算コスト図の番号は未定です。
- **Figure 2 の別レイアウト**:`docs/figure2_review_notes.md` の提案は実装していません。キャプションの追記(10.1)で、2b の ARI / NMI と kNN 精度の区別、20 値の平均であることを補っています。
- 論文本体と他のリポジトリは編集していません。
