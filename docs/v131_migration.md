# guidedPLS v1.3.1 への移行記録(2026-12-22)

Figure 2 と査読対応実験のうち、パッケージの実装が変わった部分だけを guidedPLS v1.3.1 で再計算し、2026-12-09 の確定版(commit `cb506fa`)と照合した記録です。新しい実験条件は加えていません。

- 照合の表:`plot/Figures/v131_migration/`
- 移行前の図表:`plot/Figures/archive_pre_v131/`
- 設定:`config/config_v131.yaml`

## 1. 結論

1. **評価値は変わりません。** ARI、NMI、kNN 精度、macro-F1、balanced accuracy、クラス別指標はすべて完全一致で、kNN の予測ラベルと k-means のクラスタ割当が変わった条件は 0 件です。
2. **スコアは符号を除いて一致します。** 差は最大 3.2e-12 で、許容誤差 `1e-10 + 1e-8 × |old|` を超えた要素は 0 です。
3. **thin QR は full SVD より速く、特徴量が多いほど差が開きます。** 7,200 特徴量で 23.8 秒が 0.36 秒(65 倍)になり、ピーク RSS は 642 MB から 279 MB に減りました。900 特徴量では 1.7 倍で、メモリは変わりません。
4. **論文の数値と結論への影響はありません。** 変わるのは Figure R4(計算コスト)と Figure 2A の散布図の向きだけです(6 章)。

## 2. 再計算した範囲と再利用した範囲

| 対象 | 件数 | 計算 |
|---|---|---|
| Figure 2 の guided-PLS(correct / partial / random、4 noise × 5 seeds) | 60 fit | `guidedPLS(X1, X2, Y1, Y2, k = 4, solver = "qr", sumcor = FALSE, cortest = FALSE)` |
| 査読対応 A1、A2、B/C、D の `gpls` | 1,740 fit | 同上。`k = min(k_max, K_meta − 1)` |
| 同 `aggpca` | 1,740 fit | `aggrPCA(X1, X2, Y1, Y2, k, proj = "unit")` |
| 同 `aggpca_ls` | 1,740 fit | `aggrPCA(X1, X2, Y1, Y2, k, proj = "ls")` |
| 実験 E(計算コスト) | 48 プロセス | `solver = "svd"` / `"qr"` / `"irlba"`、`aggrPCA(proj = "unit")` × 4 サイズ × 3 seed |

査読対応の 5,220 fit は、12/09 版の manifest の 680 データセット(A1 60、A2 240、B/C 300、D 80)× variant × 3 手法とちょうど一対一に対応します(`revision_counts.tsv`)。失敗、警告、欠損、重複はありません。

**再利用した結果(再計算していません)**

| 対象 | 由来 |
|---|---|
| Figure 2 の `pls_paired` | 12/09 版(base R の `svd`) |
| `gpls_sqrt`、`gpls_mean`(実験側のレプリカ)、`pls_paired` | 12/08 の実行(guidedPLS v1.2.1 の private library と実験側コード) |
| 旧規則 `k_rule = "K"` の全手法 | 同上 |
| 特異値、ランク、成分ごとの診断(`spectrum_summary.tsv`、`rank_summary.tsv`、`components_summary.tsv`) | 同上。全特異値を使う解析で、v1.3.1 の `res$d`(先頭 k 個だけ)からは作れない |
| guided-CCA の全結果、`archive_guided_cca/`、`archive_fig2_k5/` | 12/09 版のまま。変更なし |

どの行がどちらに由来するかは `revision_provenance.tsv` にあります。

**入力**:データは再生成していません。Figure 2 は `output/sim/` の CSV、査読対応は `output/revision/*/sim/*/sim.rds` をそのまま読んでいます。X、Y、正解ラベル、サンプル順、seed は旧結果と同じです。入力 Y は未中心化の one-hot で、カテゴリ名と順序は両側で同じです。空のカテゴリはなく、`aggrPCA()` が除外したカテゴリもありません(全 fit で確認)。

**潜在次元数**:`aggrPCA()` は数値ランク(K − 1)を超える k で停止するため、掲載用の規則 `min(k_max, K_meta − 1)` を直接指定しました。K = 20 では評価用の k は 10 で、数値ランクの 19 とは別です。ランクの値は旧結果のものです。

## 3. 実行環境

| 用途 | guidedPLS | R | BLAS / LAPACK | スレッド |
|---|---|---|---|---|
| **v1.3.1 の fit と実験 E(正式)** | 1.3.1、コンテナ `ghcr.io/rikenbit/guidedpls:e6c1678` | 4.7.0 | OpenBLAS 0.3.32 | `OPENBLAS_NUM_THREADS=1` |
| 評価、集計、図 | 使わない | 4.5.1(conda 環境 `r-guidedpls`) | OpenBLAS 0.3.30 | 1 |
| 照合用(専用ライブラリ `output/v131/Rlib`、SHA `e6c1678…`) | 1.3.1 | 4.5.1 | OpenBLAS 0.3.30 | 1 |
| 旧結果:Figure 2 | 1.2.0(conda 環境) | 4.5.1 | OpenBLAS 0.3.30 | 未固定 |
| 旧結果:査読対応 | 1.2.1(`output/revision/Rlib`) | 4.5.1 | OpenBLAS 0.3.30 | 1 |

- 実行ホストは `koki-ws-01`、ソースは commit `cb506fa` に本移行の変更を加えた作業ツリーです。
- 各 fit プロセスは、読み込んだ guidedPLS の版を確認し、違えば停止します。専用ライブラリを使う場合は導入場所と SHA も確認します。コンテナのパッケージはソースから `R CMD INSTALL` されていて SHA の記録を持たないので、コンテナ内では版だけを確認し、SHA はイメージのタグで固定しています。
- 740 の fit プロセスがすべて同じコンテナで動いたことは `environment_runs.tsv` に記録しています。
- コンテナ内では R の設定が `OMP_NUM_THREADS=2` に上書きしますが、OpenBLAS は `OPENBLAS_NUM_THREADS=1` に従います。実験 E の CPU 時間と経過時間の比は全 48 プロセスで 0.97–1.02 で、1 スレッドで動いています。
- conda 環境(v1.2.0)と `output/revision/Rlib`(v1.2.1)は変更していません。旧出力 6,537 ファイルの SHA-256 が作業の前後で一致することを確認しました。
- singularity は conda 環境 `pot_0.9.4` の 3.8.6 を使いました。setuid なしの版は `.sif` を実行のたびに展開するので、sandbox を作って渡しています。

## 4. 旧結果との照合

許容誤差は `|new − old| ≤ 1e-10 + 1e-8 × |old|` です。符号は成分ごとに X1 と X2 に共通の符号を 1 つだけ決めて合わせました。要素ごとの絶対値や、モダリティ別の符号合わせは使っていません。

### 4.1 小規模照合(全件実行の前)

`src/v131/test_v131.R` の 19 項目が、専用ライブラリとコンテナの両方ですべて合格しました(`small_scale_checks.log`)。

- 極小データで、旧実装(full SVD のレプリカ)と `solver = "svd"`、`"qr"`、`"auto"` が一致。
- `"auto"` は K < p1, p2 で `qr`、`fullrank = FALSE` で `irlba`、K ≥ p1 で `svd` を選ぶ。
- `aggrPCA()` は旧 `fit_aggpca()` と同じ proj、同じ k で一致。k = K では停止する。
- 代表 7 データセット(均衡、強い逆方向不均衡、K = 20、ラベル破損を含む)で、保存済みの旧スコアと一致。

### 4.2 スコアと特異値

| 対象 | fit | 比較した要素 | 完全一致 | 許容内 | 超過 | 最大絶対差 | 特異値の最大相対差 |
|---|---|---|---|---|---|---|---|
| Figure 2 guided-PLS | 60 | 240,000 | 112,822 | 127,178 | 0 | 3.9e-13 | 1.8e-15 |
| 査読対応 `gpls` | 1,740 | 8,640,000 | 381,160 | 8,258,840 | 0 | 3.2e-12 | 9.8e-15 |
| 査読対応 `aggpca` | 1,740 | 8,640,000 | 300,786 | 8,339,214 | 0 | 1.2e-13 | 9.9e-15 |
| 査読対応 `aggpca_ls` | 1,740 | 8,640,000 | 227,366 | 8,412,634 | 0 | 1.7e-13 | 9.9e-15 |

- 非有限値はありません。
- **符号が反転した成分**は、Figure 2 で 240 成分中 123、査読対応の `gpls` で 8,040 成分中 4,598、`aggpca` と `aggpca_ls` でそれぞれ 8,040 成分中 67 です。X1 と X2 で符号の向きが食い違った成分は 0 です。
- 特異値の相対的な間隔は最小でも 5.5e-4 で、重複特異値による基底の回転は起きていません。列空間のずれ(最大主角の sin)は最大 1.3e-13、モダリティ間距離の差は最大 6.3e-12 です。
- 特異値の比較は、新旧で共通に保存されている先頭 k 個です。旧表の値は 15 桁で書かれているため、1e-14 程度の差は表記の丸めです。
- Figure 2 は loading も照合しました(旧 `model.RData`)。最大絶対差は 1.4e-14 です。

### 4.3 評価値

| 対象 | 行数 | 完全一致 | 許容内 | 超過 | 欠損 | 最大絶対差 |
|---|---|---|---|---|---|---|
| Figure 2(11 指標 × 60) | 660 | 619 | 41 | 0 | 0 | 3.2e-14 |
| 査読対応の指標(15 指標) | 110,700 | 106,779 | 3,921 | 0 | 0 | 3.2e-14 |
| 査読対応のクラス別指標(recall、precision、F1、件数) | 531,000 | 531,000 | 0 | 0 | 0 | 0 |

- 完全一致でない行は、連続量の latent correlation(査読対応の 3,921 行、Figure 2 の 36 行)と silhouette(Figure 2 の 5 行)だけです。
- ARI、NMI、kNN 精度(両方向と平均)、macro-F1、balanced accuracy はすべて完全一致です。

### 4.4 予測ラベルとクラスタ割当

旧予測は保存されていないので、旧スコアから同じ評価関数(kNN k = 5、k-means は `nstart = 20`、データセットの seed)で復元しました。復元した旧評価値は保存値と 6e-16 以内で一致します。

| 対象 | 比較した条件 | kNN の予測ラベル | 変わったラベル | 変わったクラスタ割当 |
|---|---|---|---|---|
| Figure 2 | 60 | 60,000 | 0 | 0 |
| 査読対応(3 手法 × variant × 評価ラベル階層) | 7,380 | 8,100,000 | 0 | 0 |

クラスタ番号の置換は同一視しています。例外の一覧(`revision_exceptions_metrics.tsv`、`revision_exceptions_assignments.tsv`)は 0 行です。

### 4.5 コンテナと専用ライブラリの一致

Figure 2 の 60 fit は両方の環境で実行しました。スコアは成分の符号が違う場合があり、guided-PLS の評価値 660 行のうち 632 行が完全一致、残りの差は最大 3.0e-15 です。**成分の符号はソルバーだけでなく BLAS の版にも依存します。**

## 5. 実験 E:QR の効果

`src/revision/bench_cost.R` と同じ条件です(N = 500、K = 5、k = 4、noise = 0.8、p2 = 0.8 × p1、seed 1–3、同じ seed なら同じ入力)。手法、サイズ、seed ごとに独立した R プロセスで、1 本ずつ直列に測りました。時間は fit だけの経過時間で、データ生成、R の起動、パッケージの読み込み、照合用スコアの保存は含みません。

**正式な計測**(コンテナ、3 回の平均。各回の値は `cost_runs.tsv`)

| 特徴量数(p1 + p2) | full SVD | thin QR | 倍率(SVD / QR) | 切断 SVD(irlba) | Aggregated PCA |
|---|---|---|---|---|---|
| 900 | 0.075 s | 0.043 s | 1.7 | 0.052 s | 0.008 s |
| 1,800 | 0.434 s | 0.061 s | 7.2 | 0.091 s | 0.012 s |
| 3,600 | 2.75 s | 0.186 s | 14.8 | 0.425 s | 0.020 s |
| 7,200 | 23.8 s | 0.364 s | 65.5 | 1.09 s | 0.035 s |

| 特徴量数 | ピーク RSS:full SVD | thin QR | 変化率 | 切断 SVD | Aggregated PCA | fit 前のピーク RSS |
|---|---|---|---|---|---|---|
| 900 | 184 MB | 183 MB | −0.4% | 183 MB | 154 MB | 153 MB |
| 1,800 | 192 MB | 192 MB | +0.2% | 191 MB | 163 MB | 163 MB |
| 3,600 | 279 MB | 211 MB | −24.6% | 234 MB | 177 MB | 177 MB |
| 7,200 | 642 MB | 279 MB | −56.6% | 376 MB | 197 MB | 189 MB |

- 反復間の SD は、full SVD の 7,200 特徴量で 0.23 秒、thin QR は全サイズで 0.006 秒以下です。
- **速くならない、または差が小さい条件**:900 特徴量では差は 0.03 秒(1.7 倍)で、thin QR の 1 回目だけ 0.050 秒でした(2、3 回目は 0.040 秒)。ピーク RSS は 1,800 特徴量以下では変わりません。この範囲では、ピークの大半を fit 前に確保した入力データと R 本体が占めています。
- ピーク RSS はプロセス全体の値(`VmHWM`)で、fit 前の値を含みます。R ヒープの最大使用量は、7,200 特徴量で full SVD 829 MB、thin QR 225 MB です。
- thin QR は切断 SVD(irlba)よりも速く(7,200 特徴量で 0.36 秒対 1.09 秒)、結果は full SVD と同じ厳密解です。
- 時間を測った fit のスコアは、計測区間の外で `solver = "svd"` と照合しました。thin QR、irlba とも最大差 8e-14 で、超過は 0 です(`cost_score_check.tsv`)。

**参考:conda 環境の R での計測**(R 4.5.1、OpenBLAS 0.3.30、専用ライブラリ。`cost_runs_native_reference.tsv`)

| 特徴量数 | full SVD | thin QR | 倍率 | ピーク RSS の変化率 |
|---|---|---|---|---|
| 900 | 0.074 s | 0.043 s | 1.7 | −0.5% |
| 1,800 | 0.417 s | 0.072 s | 5.8 | +0.7% |
| 3,600 | 2.48 s | 0.205 s | 12.1 | −24.7% |
| 7,200 | 22.2 s | 0.401 s | 55.4 | −62.0% |

傾向は同じです。

**v1.2.1 の記録との関係**:12/08 の記録(`cost_summary_v1.2.1_reference.tsv`)では、v1.2.1 の full SVD は 7,200 特徴量で 69 秒でした。今回の v1.3.1 の `solver = "svd"` は同じ計算で 22–24 秒です。12/08 は他の計算と並走していたので、この差を版の違いによるものとは言えません。QR の効果は、同じ日に同じ条件で測った `svd` と `qr` の比で示しています。

**計測時の負荷**:計測ジョブどうしは並走させていませんが、同じ計算機で別の解析が動いていました(開始時の 1 分間の load average は 4–19、32 コア)。CPU 時間と経過時間が一致しているので、計測プロセスが待たされた形跡はありません。

## 6. 論文の数値、図、結論への影響

| 対象 | 影響 |
|---|---|
| Figure 2B、2C、凡例 | 画素単位で 12/09 版と同一 |
| **Figure 2A(潜在空間の散布図)** | **向きが変わります。** 代表データ(noise 0.8、seed 1)の correct と random で、4 成分のうち 3 成分の符号が反転しました。クラスの配置と重なり方は同じです |
| `Fig2_summary_table.csv` | 880 行のうち 41 行(latent correlation と silhouette)が 3.2e-14 以下で変化 |
| Figure R1、R2、R3、補足図 4 点 | 画素単位で 12/09 版と同一 |
| **Figure R4(計算コスト)** | **差し替え。** 系列は thin QR(既定)、full SVD、切断 SVD、Aggregated PCA |
| `summary.tsv` | 平均が変わったのは 15,330 行のうち 81 行(すべて latent correlation、2e-15 以下)。SD と信頼区間を含めた差は最大 3.1e-15 |
| `paired_differences.tsv`、`perclass_summary.tsv`、`metrics_per_seed.tsv.gz`、`rank_summary.tsv`、`spectrum_summary.tsv`、`components_summary.tsv`、`manifest_datasets.tsv`、`manifest_design.tsv` | 12/09 版とバイト単位で同一。95% 信頼区間、対応のある差、検定、BH 補正の対象集合は変わっていません |
| `cost_summary.tsv` | v1.3.1 の計測値に差し替え。v1.2.1 の記録は `cost_summary_v1.2.1_reference.tsv` |
| `fit_cost_summary.tsv` | `gpls`、`aggpca`、`aggpca_ls` の 75 行を v1.3.1 の fit 記録に差し替え。`k_fit` は K から min(k_max, K − 1) に変わり、`replica_maxdiff`(レプリカとの差、12/08 は最大 2.3e-12)は空欄。12/08 の値は `archive_pre_v131/` にあります |
| `manifest_software.tsv` | 版と実行環境を更新 |

**文書で直した記述**:「full SVD が既定」は v1.2.x までの動作です。v1.3.x の既定(`solver = "auto"`)は、K < p1, p2 のとき thin QR を選びます。`docs/revision_summary.md`、`docs/revision_simulation_summary.md` の計算コストの節を v1.3.1 の値に直しました。

**結論への影響**:性能に関する結論(guided-PLS と aggregated PCA の比較、粒度、不均衡、メタデータ品質)は変わりません。計算コストについては、「切断 SVD を使えば軽い」から「既定のままで軽い(7,200 特徴量で 0.36 秒)」に変わります。Aggregated PCA が最も軽いという順位は同じです。

## 7. 再実行の方法

```bash
export PATH=<conda>/envs/r-guidedpls/bin:$PATH:<singularity のある場所>

# sandbox を 1 回だけ作る(setuid なしの singularity の場合)
singularity build --sandbox <SB> docker://ghcr.io/rikenbit/guidedpls:e6c1678

# Figure 2(guided-PLS 60 fit、評価、照合、図)
snakemake -s workflow/Snakefile --cores 12 \
    --use-singularity --singularity-args "-B /data2" --config v131_container=<SB>

# 査読対応(5,220 fit、評価、照合、実験 E、集計、図)。Figure 2 の照合が先
snakemake -s workflow/Snakefile_revision --cores 20 --retries 3 \
    --use-singularity --singularity-args "-B /data2" --config v131_container=<SB>

# 参考:conda 環境の R での実験 E(直列)
bash src/v131/run_cost_native.sh output/v131/cost_native
```

- `--use-singularity` を付けなければ、専用ライブラリ `output/v131/Rlib`(`v131_setup_rlib` が固定 SHA で導入)で動きます。
- **dry-run は実行時と同じコンテナのオプションを付けてください。** Snakemake はコンテナの指定が変わると「ソフトウェア環境が変わった」と判断し、740 の fit を再実行しようとします。オプションなしで確認する場合は `--rerun-triggers mtime` を付けます。
- `--config` は最後に書きます(後ろのターゲットを取り込むため)。
- `output/v131` は `/data2/dev/guidedPLS-experiments-sim-output/v131` へのシンボリックリンクです(ルートディスクの空きが 2 GB を切ったため)。`-B /data2` はそのための指定です。
- 旧結果(`output/sim/`、`output/analysis/`、`output/evaluation/`、`output/revision/`)は現在の表の入力です。削除や全面的な再実行をしないでください。

## 8. 追加・変更したファイル

| ファイル | 内容 |
|---|---|
| `config/config_v131.yaml` | 版、SHA、専用ライブラリ、出力先、置き換える手法 |
| `workflow/v131_common.smk`、`workflow/revision_v131.smk` | v1.3.1 のルール(fit、評価、照合、表の差し込み、実験 E、照合のまとめ) |
| `workflow/Snakefile`、`analysis.smk`、`evaluation.smk`、`plot.smk` | Figure 2 の guided-PLS を v1.3.1 に切り替え。`pls_paired` は旧結果 |
| `workflow/Snakefile_revision`、`revision_plot.smk` | 集計の入力を差し込み後の表に変更。`archive_guided_cca/` は再生成しない |
| `src/v131/` | 版の確認、小規模照合、照合、表の差し込み、計測、環境の記録 |
| `src/revision/run_methods_v131.R` | `gpls`、`aggpca`、`aggpca_ls` だけを実行 |
| `src/run_guidedpls.R` | 専用ライブラリの指定と版の確認、`solver` の指定 |
| `src/revision/evaluate_revision.R` | 評価する `k_rule` を引数で選べるようにした(既定は従来どおり) |
| `src/revision/summarize_revision.R`、`plot_revision.R`、`src/plot_figure2.R` | 計算コストの表と Figure R4、ソフトウェアの記録、スコアの場所 |
| `plot/Figures/v131_migration/` | 照合の表(件数、スコア、評価値、割当、例外、計測値、環境) |
| `plot/Figures/archive_pre_v131/` | 移行前の図表(12/09 版) |

`src/revision/common.R` と `methods.R` は変更していません(変更すると v1.2.1 の全 fit が再実行の対象になるため)。

## 9. 例外と未解決事項

- 説明のつかない差はありません。許容誤差を超えた値、変わった予測ラベル、変わったクラスタ割当はいずれも 0 件です。
- 実行中に起きたこと:singularity の起動が一時的に失敗して 2 回中断し、続きから再開しました(原因は、別の作業で conda 環境 `snakemake` の singularity が入れ替わったこと。別の環境の singularity に切り替えて解決)。失敗したのはコンテナの起動で、fit の結果には影響していません。
- 残る注意点は 2 つです。Figure 2A の向きが変わること(原稿の図を差し替える場合)と、原稿や Response to Reviewers に「full SVD が既定」「切断 SVD で 1.7 秒」と書いている場合に更新が必要なことです。どちらも原稿側の作業です。
