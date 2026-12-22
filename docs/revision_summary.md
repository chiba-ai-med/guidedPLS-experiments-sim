# 査読対応シミュレーション:論文改訂用サマリ

Bioinformatics BIOINF-2026-2613(Major Revision)に対する、このリポジトリ(シミュレーション)での追加実験のまとめです。原稿の改訂と Response to Reviewers の執筆に必要な事項だけを載せています。

- 最終確認日:2026-12-09(確認内容は 9 章)
- 改訂稿に渡す Figure 2 と計算コスト図の検算、採用する数値、英文の差し替え案:`docs/final_revision_v131.md`
- 2026-12-22:guided-PLS と aggregated PCA の fit を guidedPLS v1.3.1 で再計算しました。評価値は 12/09 版と一致し、変わったのは計算コスト(3.5)だけです。記録は `docs/v131_migration.md`
- 詳細な報告(Figure 2 修正の前後比較、再現方法、作業記録):`docs/revision_simulation_summary.md`
- 数式と実装の定義:`docs/revision_methods_formulation.md`
- 数値の出典:`plot/Figures/revision/tables/`。本書の値は、特記しない限りノイズ SD 0.8、潜在次元数 `min(k_max, K−1)`、20 seed の平均です。角括弧は 95% 信頼区間です。

## 1. 追加実験の目的と実験条件

| 実験 | 目的 | データ | 変化させた要因 | ノイズ SD | seed |
|---|---|---|---|---|---|
| A1 `gran_fixed` | メタデータの粒度が性能と有効な成分数に与える影響 | 真のクラス 20(階層 3→5→10→20)、各 30 サンプル、N=600、潜在次元 10 | メタデータの粒度 K = 3 / 5 / 10 / 20(データは共通) | 0.4, 0.8, 1.2 | 1–20 |
| A2 `gran_matched` | カテゴリ数そのものの影響 | 真のクラス数 = K、N=600、潜在次元 10 | K = 3 / 5 / 10 / 20 | 0.4, 0.8, 1.2 | 1–20 |
| B/C `imbalance` | クラスサイズ不均衡の影響と、メタデータ正規化の効果 | K=5、N=500、潜在次元 5 | クラスサイズ分布 5 種 × 正規化 3 種 | 0.4, 0.8, 1.2 | 1–20 |
| D `corruption` | メタデータの品質への依存性。メタデータのみを使うベースラインとの比較 | Figure 2 と同じ生成スクリプト、同じ引数 | 誤ラベル率 0–0.8(0.1 刻み)、correct / partial(50%)/ random | 0.2, 0.4, 0.6, 0.8 | 1–20 |
| E `cost` | 計算時間とメモリ | K=5、N=500 | 特徴量数 p1 = 500 / 1000 / 2000 / 4000(p2 = 0.8 p1) | 0.8 | 1–3 |

- 特徴量数は 500 / 400(E を除く)、クラス内の潜在 SD は 0.3 で、Figure 2 と同じです。
- 不均衡のクラスサイズ:balanced(100×5)、moderate(180, 130, 95, 60, 35)、high(320, 100, 50, 20, 10)。「同じ」は両モダリティで同じ並び、「逆順」は X2 のクラスサイズが逆順です。
- データセットは 680 個(A1 60、A2 240、B/C 300、D 80)、fit は 14,600 回で、すべて正常終了しました。seed は全条件で同じ 1–20 を使っており、D のノイズ 0.4 / 0.8 の 40 個は B/C の balanced と同じデータなので、数値的に別のデータは 640 組です。独立なデータセットの数としては書けません(`docs/final_revision_v131.md` 6.1)。
- 手法間の比較はすべて同一データセット上で行っています。BLAS は 1 スレッドです。
- 潜在次元数は全手法共通で `min(k_max, K−1)` です(`k_max` は生成モデルの潜在次元 5 または 10)。評価ラベルは使っていません。旧規則 `min(k_max, K)` の結果も表に残しています(列 `k_rule`)。

**既存 Figure 2 の修正**(追加実験ではなく修正)

- 潜在次元数を 5 から 4(= K−1)に変更しました。K=5 では cross-association 行列のランクが 4 で、第 5 成分は数値的に不定だったためです。
- 評価の k-means の seed を固定しました。
- シミュレーション条件、入力データ、比較条件は変えていません。

## 2. 比較手法と評価指標

**手法**

| 名称(表中の `method`) | 内容 | 位置づけ |
|---|---|---|
| guided-PLS(`gpls`) | パッケージの標準動作。クラスサイズで正規化しない | 提案手法 |
| guided-PLS sqrt(`gpls_sqrt`) | カテゴリの重みを 1/√(n1k·n2k) にした変種 | **実験側の変種**。パッケージにはない |
| guided-PLS mean(`gpls_mean`) | カテゴリ平均で集約した変種 | **実験側の変種**。パッケージにはない |
| Metadata-aggregated PCA(`aggpca`) | カテゴリ平均の行列を結合して SVD。単位ノルムの loading で射影 | メタデータのみのベースライン |
| Metadata-aggregated PCA (LS)(`aggpca_ls`) | 同じ分解で、最小二乗射影 `L(LᵀL)⁻¹` を使う | メタデータのみのベースライン |
| Paired PLS(`pls_paired`) | 対応のあるサンプルでの 2 ブロック PLS(D と Figure 2 のみ) | 参照(positive control) |

- guided-PLS は `guidedPLS(solver = "qr")`、aggregated PCA は `aggrPCA(proj = "unit" / "ls")` で計算しています(guidedPLS v1.3.1)。12/08 の実行では v1.2.1 の full SVD と実験側の実装を使っており、両者の評価値は一致します。
- 正規化の変種はパッケージの計算を再現したレプリカで計算しています。非正規化のレプリカとパッケージ(v1.2.1)の差は、12/08 の全 fit で最大 2.3e-12 です(`plot/Figures/archive_pre_v131/revision/tables/fit_cost_summary.tsv`)。実験からパッケージの仕様と既定値は変更していません。
- **Metadata-guided CCA** は検討しましたが、比較対象から除外しました(5.3)。
- **Multi-block PLS** は実験していません(5.4)。

**評価指標**

| 指標 | 定義 |
|---|---|
| kNN label-transfer 精度 | 一方のモダリティのスコアを参照に、他方のサンプルのクラスを k=5 の多数決で予測。X1→X2 と X2→X1 の平均 |
| macro-F1、balanced accuracy、クラスごとの精度 | 同じ kNN 予測から計算(不均衡の評価用) |
| ARI、NMI | モダリティごとに k-means(中心数 = 真のクラス数、`nstart=20`、seed 固定)。X1 と X2 の平均 |
| latent correlation | 成分ごとの、真の潜在因子との最大絶対相関の平均 |
| 数値ランク、有効ランク、成分ごとの相関比 η² | cross-association 行列(または集約行列)の特異値から計算 |
| 計算時間、ピークメモリ | fit のみの経過時間と、プロセスのピーク RSS |

統計:20 seed の平均と 95% 信頼区間。guided-PLS との対応のある差には paired t 検定と Wilcoxon 検定(BH 補正)を付けています。

## 3. 主要な結果

### 3.1 メタデータの粒度(A1、Figure R1)

真の 20 クラスに対する kNN label-transfer 精度:

| 手法 | K=3(2 成分) | K=5(4 成分) | K=10(9 成分) | K=20(10 成分) |
|---|---|---|---|---|
| guided-PLS | 0.424 [0.403, 0.446] | 0.664 [0.635, 0.692] | 0.831 [0.815, 0.847] | 0.958 [0.953, 0.964] |
| Aggregated PCA | 0.463 [0.442, 0.483] | 0.694 [0.664, 0.725] | 0.845 [0.826, 0.864] | 0.958 [0.951, 0.965] |
| Aggregated PCA (LS) | 0.464 [0.445, 0.483] | 0.698 [0.668, 0.729] | 0.855 [0.837, 0.873] | 0.967 [0.963, 0.972] |

- ARI も粒度とともに上がります(guided-PLS で 0.294 → 0.521 → 0.712 → 0.854)。
- 粗い 5 クラスに対する guided-PLS の kNN 精度は、K=3 で 0.841、K=5 で 0.994、K≥10 で 0.999 です。
- cross-association 行列の数値ランクは、60 データセットすべてでちょうど K−1 でした(K=3 / 5 / 10 / 20 で 2 / 4 / 9 / 19)。エントロピー有効ランクは 1.92 / 3.41 / 5.69 / 9.03 です。
- 成分ごとの相関比 η² は K 番目の成分で急落します(K=5 の第 5 成分 0.08、それ以前は 0.46 以上)。
- aggregated PCA との対応のある差(aggregated PCA − guided-PLS)は K=3 で +0.038 [+0.028, +0.049]、K=5 で +0.031 [+0.023, +0.039]、K=10 で +0.014 [+0.008, +0.020]、K=20 で −0.001 [−0.004, +0.003] です。

### 3.2 カテゴリ数(A2、補足図)

真のクラス数と K を同時に変えた場合、全手法の kNN 精度は 0.98 以上でした(ノイズ 0.8 では 0.998 以上)。手法間の差はほとんど出ていません。K=20 の ARI は全手法で 0.92–0.93 です。

### 3.3 クラスサイズ不均衡と正規化(B/C、Figure R2)

kNN label-transfer の macro-F1:

| 手法 | Balanced | Moderate(同じ) | Moderate(逆順) | High(同じ) | High(逆順) |
|---|---|---|---|---|---|
| guided-PLS(非正規化、標準) | 0.979 | 0.970 | 0.890 | 0.946 | 0.667 |
| guided-PLS sqrt | 0.979 | 0.978 | 0.962 | 0.986 | 0.816 |
| guided-PLS mean | 0.979 | 0.983 | 0.904 | 0.991 | 0.588 |
| Aggregated PCA | 0.985 | 0.988 | 0.926 | 0.994 | 0.632 |
| Aggregated PCA (LS) | 0.985 | 0.989 | 0.977 | 0.995 | 0.954 |

ARI(k-means):

| 手法 | Balanced | Moderate(同じ) | Moderate(逆順) | High(同じ) | High(逆順) |
|---|---|---|---|---|---|
| guided-PLS(非正規化、標準) | 0.958 | 0.935 | 0.939 | 0.622 | 0.633 |
| guided-PLS sqrt | 0.958 | 0.958 | 0.957 | 0.870 | 0.869 |
| guided-PLS mean | 0.958 | 0.962 | 0.965 | 0.945 | 0.954 |
| Aggregated PCA | 0.971 | 0.977 | 0.974 | 0.939 | 0.925 |
| Aggregated PCA (LS) | 0.970 | 0.975 | 0.976 | 0.949 | 0.693 |

- 均衡データでは正規化 3 条件は数値的に同一です。
- High(同じ)では、非正規化の guided-PLS は全体の kNN 精度が 0.984 でも、10 サンプルのクラスの精度は X1→X2 方向で 0.65 です。sqrt と mean では 0.94 以上になります。
- High(逆順)の macro-F1 で、guided-PLS との対応のある差は sqrt が +0.148 [+0.087, +0.209]、mean が −0.080 [−0.157, −0.002]、aggregated PCA (LS) が +0.286 [+0.221, +0.352] です。
- 特異値の偏り(participation ratio)は High(同じ)で非正規化 1.22、sqrt 1.74、mean 2.51 です。

### 3.4 メタデータの品質(D、Figure R3)

kNN label-transfer 精度:

| 手法 | Correct | 誤ラベル 30% | Partial(50%) | Random |
|---|---|---|---|---|
| guided-PLS | 0.979 [0.972, 0.986] | 0.912 [0.888, 0.936] | 0.802 [0.757, 0.847] | 0.215 [0.184, 0.246] |
| Aggregated PCA | 0.985 [0.980, 0.990] | 0.920 [0.900, 0.941] | 0.815 [0.775, 0.855] | 0.216 [0.181, 0.251] |
| Aggregated PCA (LS) | 0.985 [0.980, 0.990] | 0.925 [0.904, 0.946] | 0.817 [0.775, 0.860] | 0.217 [0.181, 0.252] |
| Paired PLS(参照、4 成分) | 0.931 [0.908, 0.953] | — | — | — |

- guided-PLS の kNN 精度は、誤ラベル率 0 / 20 / 40 / 60 / 80% で 0.979 / 0.942 / 0.865 / 0.672 / 0.196 です。aggregated PCA (LS) は 0.985 / 0.952 / 0.884 / 0.695 / 0.194 で、ほぼ同じ曲線です。
- aggregated PCA (LS) と guided-PLS の対応のある差は、Correct で +0.006 [+0.004, +0.009]、誤ラベル 30% で +0.013 [+0.007, +0.019]、60% で +0.023 [+0.009, +0.037] です。
- ノイズが小さく誤ラベルが多い条件では差が広がります(ノイズ 0.2、Partial:guided-PLS 0.967、aggregated PCA (LS) 0.994、guided-PLS mean 0.994、aggregated PCA 0.902)。
- 正しいメタデータでの ARI は guided-PLS 0.958、aggregated PCA 0.971、paired PLS 0.848 です。

### 3.5 計算コスト(E、Figure R4)

N=500、1 スレッド、3 回の平均です。guidedPLS v1.3.1 で 2026-12-22 に測り直した値です(`docs/v131_migration.md` 5 章)。

| 手法 | 900 特徴量 | 1,800 | 3,600 | 7,200 | 7,200 でのピーク RSS |
|---|---|---|---|---|---|
| Aggregated PCA(`aggrPCA`) | 0.008 s | 0.012 s | 0.020 s | 0.035 s | 197 MB |
| guided-PLS(thin QR、v1.3.x の既定) | 0.043 s | 0.061 s | 0.19 s | 0.36 s | 279 MB |
| guided-PLS(切断 SVD、`solver="irlba"`) | 0.052 s | 0.091 s | 0.43 s | 1.1 s | 376 MB |
| guided-PLS(full SVD、`solver="svd"`。v1.2.x までの既定) | 0.075 s | 0.43 s | 2.8 s | 24 s | 642 MB |

- thin QR は full SVD と同じ厳密解で、7,200 特徴量では 65 倍速く、ピーク RSS は 57% 小さくなります。900 特徴量では 1.7 倍で、ピーク RSS は変わりません。
- 12/08 に v1.2.1 で測った値(full SVD 69 秒、切断 SVD 1.7 秒、aggregated PCA 0.19 秒)は `cost_summary_v1.2.1_reference.tsv` に残しています。他の計算と並走していた日の計測なので、上の表の値とは比べられません。

### 3.6 Figure 2 の修正の影響(ノイズ SD 0.8、5 seed の平均)

| 条件 | 指標 | 改訂前(5 成分) | 改訂後(4 成分) |
|---|---|---|---|
| guided-PLS(correct) | ARI | 0.940 | 0.940 |
| | kNN 精度 | 0.966 | 0.969 |
| | latent correlation | 0.485 | 0.590 |
| guided-PLS(partial) | ARI | 0.638 | 0.639 |
| | kNN 精度 | 0.777 | 0.793 |
| guided-PLS(random) | ARI | 0.116 | 0.116 |
| | kNN 精度 | 0.233 | 0.234 |
| Paired PLS | ARI | 0.761 | 0.770 |
| | kNN 精度 | 0.902 | 0.902 |

- ARI、NMI、kNN 精度の変化は小さく、条件間の順位は変わりません。
- **latent correlation は全条件で +0.04 〜 +0.12 上がります。** 原稿本文にこの指標の数値がある場合は更新が必要です。
- 全ノイズ水準、全指標の比較は `plot/Figures/supplementary/Fig2_k5_vs_k4_comparison.csv` にあります。

## 4. 結果から支持される主張

1. **有効な成分数はメタデータのカテゴリ数で決まり、最大 K−1 個です。** 数値ランクは全データセットで K−1 に一致し、K 番目の成分は情報を持ちません(3.1)。Figure 2 の成分数の修正はこの結果に基づきます。
2. **メタデータの粒度が性能の上限を決めます。** メタデータと同じ粒度の構造は復元できます(K=5 で 5 クラスの kNN 精度 0.994)。粒度が細かいほど細かい構造の復元も良くなります(3.1)。
3. **正しいメタデータがあれば、guided-PLS は対応サンプルを使う paired PLS と同等以上です。** ノイズ 0.8 で kNN 精度 0.979 対 0.931、ノイズ 0.2–0.4 では両者とも 0.997 以上です(3.4)。Figure 2 の主張は維持されます。
4. **メタデータの品質が下がると性能は連続的に下がり、ランダムではチャンスレベルになります。** 誤ラベル率 40% までは緩やかで(0.979 → 0.865)、60% 以上で大きく下がります(3.4)。
5. **現行の guided-PLS(非正規化)は、クラスサイズ不均衡で少数クラスの性能が落ちます。** 実験側の sqrt 正規化は、今回試した 3 条件の中では不均衡の種類によらず比較的安定でした(3.3)。
6. **計算コストは小さく、既定の設定(thin QR)で 7,200 特徴量を 0.36 秒で処理します。** p1 × p2 の行列を作らずに厳密解が得られます(3.5)。
7. **均衡データでは、guided-PLS と aggregated PCA の性能はほぼ同等です。** kNN 精度の差は 0.006(Correct、ノイズ 0.8)です(3.4)。

## 5. 結果から支持されない主張と限界

### 5.1 支持されない主張

- **「guided-PLS は、メタデータのみを使うベースラインより優れている」は支持されません。**
  - aggregated PCA (LS) との比較では、kNN 精度(メタデータがランダムの条件を除く 119 条件)のうち 76 条件で aggregated PCA (LS) が有意に上で(paired t、BH 補正後 p < 0.05)、guided-PLS が有意に上の条件は 0 でした。残り 43 条件は有意差なしです。ARI では 46 条件、0 条件、73 条件です。
  - 単位ノルム射影の aggregated PCA との比較では、kNN 精度で aggregated PCA が有意に上の条件が 45、guided-PLS が有意に上の条件が 3、有意差なしが 71 です。guided-PLS が上の 3 条件はすべて逆順の不均衡です(High 逆順のノイズ 0.8 と 1.2、Moderate 逆順のノイズ 1.2)。
  - 差の大きさは、均衡データでは小さく(kNN 精度で 0.006–0.04)、逆順の不均衡では大きくなります(High 逆順の macro-F1 で 0.954 対 0.667)。
- **「guided-PLS はメタデータより細かい構造を復元できる」は支持されません。** K=3 のメタデータでは、20 クラスの kNN 精度は 0.424 です(3.1)。
- **「guided-PLS はクラスサイズ不均衡に頑健である」は、標準動作については支持されません。** High(同じ)で ARI 0.622、最少クラスの精度 0.65 です(3.3)。
- **「平均正規化すれば不均衡の問題は解決する」も支持されません。** モダリティ間で分布が逆転すると、mean 正規化は非正規化より label transfer が悪化します(macro-F1 0.588 対 0.667)。最良の sqrt でも 0.816 です。
- **「メタデータの誤りに対して guided-PLS が他の手法より頑健である」も支持されません。** 誤ラベルへの依存性は aggregated PCA とほぼ同じで、aggregated PCA (LS) が全域でわずかに上です(3.4)。

### 5.2 guided-PLS 側が上回った結果(限定的)

- High(逆順)の ARI では、guided-PLS mean(0.954)が aggregated PCA (LS)(0.693)を上回ります。ただし mean 正規化は実験側の変種で、同じ条件の label transfer は最も悪い手法です(macro-F1 0.588)。
- 単位ノルム射影の aggregated PCA に対しては、逆順の不均衡の 3 条件で標準の guided-PLS の kNN 精度が有意に上です(5.1)。

### 5.3 Metadata-guided CCA を比較対象から除外した理由

改訂論文の図表には含めません。検討した結果は次のとおりで、数値は `plot/Figures/revision/archive_guided_cca/` に保存しています。

| 理由 | 確認した事実 |
|---|---|
| 実装上の問題 | パッケージ v1.2.0 の `guidedPLS(sumcor=TRUE)` は実行時エラーで止まる。v1.2.1 は動くが、±ρ の固有値対を両方選ぶため kNN 精度が全条件でチャンスレベル(5 クラスで 0.200、20 クラスで 0.050) |
| 正則化パラメータへの強い依存 | 固有値選択を直した実験側の版で、kNN 精度(Correct / 誤ラベル 30% / 50%)は λ=1e-6(既定)で 0.734 / 0.513 / 0.338、λ=0.01 で 1.000 / 0.662 / 0.407、λ=1 で 0.997 / 0.781 / 0.536、λ=100 で 0.985 / 0.921 / 0.807(guided-PLS は 0.979 / 0.912 / 0.802)。評価ラベルなしに選べる単一の λ がない |
| 計算コスト | 7,200 特徴量、N=500 で、パッケージ版は 526 秒・4.2 GB、実験側の版は 99 秒・0.87 GB |

Reviewer 2 は guided CCA を比較候補として例示しています。Response to Reviewers では、検討したうえで上の理由により採用しなかったと説明する方針です。追加実験とパッケージの修正は行いません。

### 5.4 Multi-block PLS を実験しなかった理由

1. 標準的な Multi-block PLS は全ブロックで対応する観測サンプルを必要とし、サンプルが対応しない diagonal integration には直接使えません。
2. メタデータで集約した 2 つの行列に PLS-SVD を適用すると、中心化と重み付けの条件によって guided-PLS と数学的に等価になります(`docs/revision_methods_formulation.md` 5 章)。カテゴリ平均で集約した場合は、本実験の guided-PLS mean と同じです。

これは数式上の議論で、実験による確認はしていません。対応サンプルを使う 2 ブロック PLS は、参照(paired PLS)として Figure 2 と Figure R3 に含めています。

### 5.5 限界

- **生成モデルが単純です。** 「クラス中心 + 等方的なノイズ」で、クラス平均がほぼ十分統計量になる設定です。カテゴリ平均だけを使う aggregated PCA に有利な設計で、実データ(特徴量ごとのスケールの違い、クラス内構造、疎性)で同じ結論になるかは、このリポジトリの結果からは言えません。
- **A2 は課題が易しく、手法間の差を識別できません**(全手法で kNN 精度 0.98 以上)。
- **正規化の比較は 3 条件、クラスサイズ分布 5 種だけです。** 「sqrt が比較的安定」は今回の条件内での観察で、一般に最適とは言えません。
- **正規化の変種は現行パッケージでは実行できません。** Y を正規化して渡しても、内部の行標準化で打ち消されます。
- **計算コストは N=500、3 回の測定です。** サンプル数を変えた測定はしていません。
- **Seurat など他の統合手法との比較は、このリポジトリでは行っていません。** 計算コストの結果が示すのは guided-PLS と aggregated PCA の絶対値だけです。
- **統計検定は多数の条件にまたがります。** BH 補正は掲載用の表の中(guided-CCA を除く比較)で行っています。
- **表の値は 2 回の実行に由来します。** `gpls`、`aggpca`、`aggpca_ls` の掲載用の値(`k_rule = "Km1"`)と計算コストは 2026-12-22 の v1.3.1 での再計算、それ以外(正規化の変種、paired PLS、旧規則 `k_rule = "K"`、特異値とランクの表)は 2026-12-08 の実行結果です。再計算した分は 12/08 の値と一対一に照合済みです(`docs/v131_migration.md`)。

## 6. 論文に掲載可能な図表とファイルパス

図はすべて PDF と PNG があります。guided-CCA は含みません。

| 内容 | ファイル | 本書の節 |
|---|---|---|
| Figure 2(4 成分に修正済み) | `plot/Figures/main/Fig2A_latent_scatter`、`Fig2B_metric_bars`、`Fig2C_noise_sweep`、凡例 `Fig2A_legend`、`Fig2_legend_methods` | 3.6 |
| メタデータの粒度とランク | `plot/Figures/revision/FigR1_granularity` | 3.1 |
| クラスサイズ不均衡 × 正規化、クラスごとの精度 | `plot/Figures/revision/FigR2_imbalance` | 3.3 |
| メタデータの品質 | `plot/Figures/revision/FigR3_metadata_quality` | 3.4 |
| 計算コスト | `plot/Figures/revision/FigR4_cost` | 3.5 |
| 補足:粒度(全ノイズ水準、kNN 精度と ARI) | `plot/Figures/revision/FigS_granularity_fixed_knn_acc`、`FigS_granularity_fixed_ARI` | 3.1 |
| 補足:カテゴリ数(A2) | `plot/Figures/revision/FigS_granularity_matched` | 3.2 |
| 補足:不均衡(全ノイズ水準) | `plot/Figures/revision/FigS_imbalance_all_noise` | 3.3 |

**集計表**(`plot/Figures/revision/tables/`)

| 内容 | ファイル |
|---|---|
| 平均、SD、95% 信頼区間(全条件、全指標) | `summary.tsv` |
| guided-PLS との対応のある差と検定 | `paired_differences.tsv` |
| seed ごとの主要指標 | `metrics_per_seed.tsv.gz` |
| クラスごとの精度(不均衡) | `perclass_summary.tsv` |
| 特異値、ランク、成分ごとの η² | `spectrum_summary.tsv`、`rank_summary.tsv`、`components_summary.tsv` |
| 計算コスト | `cost_summary.tsv`(E、プロセス単位、v1.3.1)、`cost_summary_v1.2.1_reference.tsv`(12/08 の記録)、`fit_cost_summary.tsv`(A–D の fit 時間) |
| 条件、seed、ソフトウェアの版 | `manifest_datasets.tsv`、`manifest_design.tsv`、`manifest_software.tsv` |
| Figure 2 の数値、修正前後の比較 | `plot/Figures/supplementary/Fig2_summary_table.csv`、`Fig2_k5_vs_k4_comparison.csv` |

`summary.tsv` から本書の値を引くときの絞り込み:`k_rule == "Km1"`、`noise == 0.8`。指標名は `knn_acc_mean`、`macroF1_mean`、`ARI_mean`、`NMI_mean` です。実験は `exp`(`gran_fixed`、`gran_matched`、`imbalance`、`corruption`)、条件は `scenario`、`variant`、`K_meta`、`truth_level` で選びます。

**掲載しないもの(保存用)**

| 内容 | 場所 |
|---|---|
| guided-CCA の表と、guided-CCA を含む版の図、λ の感度 | `plot/Figures/revision/archive_guided_cca/` |
| 改訂前(5 成分)の Figure 2 と数値 | `plot/Figures/archive_fig2_k5/` |
| v1.3.1 への移行前(12/09 版)の図表 | `plot/Figures/archive_pre_v131/` |
| v1.3.1 と旧結果の照合の表 | `plot/Figures/v131_migration/` |

## 7. 対応する査読コメント

| コメント | 対応する実験・資料 | 使える結果 |
|---|---|---|
| R1 Major 1(導出) | `revision_methods_formulation.md` 1 章 | パッケージの計算手順と要素ごとの定義。導出の記述は原稿側の作業 |
| R1 Major 2(スコアの定義) | 同 1 章 | サンプル単位スコアは Z = XW |
| R1 Major 4(kNN とクラスタリングの設定) | 同 7 章、本書 2 章 | k-means(`nstart=20`、seed 固定)、kNN k=5、両方向の平均 |
| R1 Major 6、R3(計算上の利点) | E、Figure R4、3.5 | 時間とピークメモリの実測値。他の統合手法との比較はない |
| **R1 Major 7(粒度と不均衡)** | A1、A2、B/C。Figure R1、R2、3.1–3.3 | ランクは K−1。不均衡で少数クラスが落ち、実験側の sqrt 正規化で緩和 |
| R1 Minor 2(seed) | 1 章、`manifest_*.tsv` | 全実験の seed を記録。評価の k-means も固定 |
| **R2 Major 1(cross-association の定義、クラスサイズ)** | `revision_methods_formulation.md` 1–2 章、B/C、Figure R2 | 要素ごとの定義。カテゴリの重みは n1k·n2k で非正規化。偏りの定量化 |
| **R2 Major 3(メタデータのみのベースライン)** | A–D、Figure R1–R3、5.1 | aggregated PCA と同一データで比較。**guided-PLS は上回らない**(そのまま報告) |
| R2 Major 3(guided CCA) | 5.3、`archive_guided_cca/` | 検討したが採用しなかった理由 |
| R2 / R3(Multi-block PLS などの多ブロック手法) | 5.4、`revision_methods_formulation.md` 5 章 | 直接適用できない理由と、等価性の議論 |
| R2 Major 5(指標の定義) | `revision_methods_formulation.md` 7 章 | kNN の k と方向、ARI / NMI の定義 |
| R3(誤差棒、p 値) | 全 Figure、`paired_differences.tsv` | 20 seed の 95% 信頼区間、対応のある差、検定 |
| (自主的な修正) | 3.6 | Figure 2 の成分数を 4 に修正 |

このリポジトリでは扱えないコメント:R1 Major 3(空間アライメント)、R1 Major 5 と R2 Major 5 後半(factor specificity などの定義)、R2 Major 2(ドナー分割)、R2 Major 4(Pamona)、R3(JIVE、MOCSS などとの比較、Fig 3–5 の統計)、R1 Minor 1(typo)。

コメント番号は査読コメントの原文と照合していません。Response to Reviewers に書く前に確認してください。

## 8. 未完了事項

**このリポジトリ内:なし。** 予定していた追加実験(A1、A2、B/C、D、E)と Figure 2 の修正はすべて完了しています。

原稿側、または他のリポジトリに残る作業:

- 原稿の改訂と Response to Reviewers の執筆。
- Figure 2 の差し替えに伴う本文の数値の更新(特に latent correlation)。
- 実データでの Metadata-aggregated PCA との比較(他のベンチマークリポジトリ。仕様は `revision_methods_formulation.md` 3 章)。
- 原稿で正規化の結果に触れる場合は、実験側の変種であることを明記する。

## 9. 最終確認の記録(2026-12-09)

| 確認項目 | 結果 |
|---|---|
| 予定した追加実験の完了 | 680 データセット、14,600 fit がすべて `status = ok`。各データセットにスコア、fit 記録、評価結果が揃っている |
| Snakemake の dry-run | Figure 2 と追加実験の両ワークフローで "Nothing to be done" |
| aggregated PCA と (LS) の結果 | A1、A2、B/C、D の全条件に `aggpca` と `aggpca_ls` があり、全セルで n = 20 |
| guided-CCA の除外 | 掲載用の表 12 種すべてに guided-CCA の行がない。図は guided-CCA を含まない設定で描画。計算結果は保存用フォルダに分離 |
| 欠損 | 評価値に欠損なし。表の空欄は paired PLS の `K_meta`(メタデータを使わない)と、レプリカ照合の対象外の手法の `replica_maxdiff` だけ |
| 集計表と元データの一致 | `summary.tsv` の 15,330 セルを fit ごとの評価結果から再計算し、最大差 7e-16。seed ごとの表は元データと差 0 |
| Figure 2 | スコア 160 ファイルがすべて 4 成分。`Fig2_summary_table.csv`(880 行)は評価結果と一致 |
| 本書の数値 | 3 章の表を集計表から引き直して照合 |
| 新旧の混在 | 図と集計表はすべて 12/09 に再生成したもの(Figure 2 は 10:40、追加実験は 11:20)。改訂前の Figure 2 と guided-CCA の結果は別フォルダにあり、掲載用フォルダには入っていない |
| 図のファイル | 全図に PDF と PNG があり、空のファイルはない |

git 管理外に、作業用のバックアップ(`output/revision/tables_before_final/`、`output/archive_fig2_k5/`)が残っています。ワークフローは参照しません。
