# Revision 追加シミュレーション:結果と考察(最終版)

Bioinformatics BIOINF-2026-2613(Major Revision)の査読コメントに対応する追加シミュレーションのまとめです。原稿と Response to Reviewers の根拠資料として使います。このリポジトリでの追加解析は本版で終了です。

- 追加実験の実行日:2026-12-08。最終修正:2026-12-09
- 論文改訂用の要約(主張できること、できないこと、図表の場所):`docs/revision_summary.md`
- 定式化と実装の詳細:`docs/revision_methods_formulation.md`
- 数値の出典:`plot/Figures/revision/tables/`(本文の値は特記しない限り 20 seed の平均と 95% 信頼区間)
- 再現方法と使用バージョン:11 章
- 2026-12-22:guided-PLS と aggregated PCA の fit を guidedPLS v1.3.1 で再計算しました(`docs/v131_migration.md`)。評価値は本書の値と一致します。計算コスト(5.5)と使用バージョン(11 章)は v1.3.1 の内容に更新しました。それ以外の記述は 12/09 時点のままです

## 1. 要点

1. **guided-PLS は Metadata-aggregated PCA を上回りませんでした。この結果をそのまま採用します。** 均衡データではほぼ同等(kNN 精度の差は 0.01 未満)で、K が小さいときと不均衡のときは aggregated PCA が上です。モダリティ間でクラスサイズ分布が逆転する条件では、最小二乗射影の aggregated PCA が大きく上回ります(macro-F1 0.95 対 0.67)。guided-PLS に有利な結果を得るための追加シミュレーションは行っていません。
2. **有効な成分数はメタデータのカテゴリ数 K で決まります。** cross-association 行列の数値ランクは全データセットでちょうど K−1 でした。真のクラスが 20 あっても K=3 のメタデータでは 2 成分しか得られず、細かいクラスの kNN 精度は 0.42 に留まります。粗いクラスの復元には K=5 で十分です(0.99)。
3. **現行の guided-PLS はクラスサイズで正規化しておらず、不均衡時に少数クラスの性能が落ちます。** 実験側で実装した 3 条件(非正規化、平方根、平均)の中では、平方根正規化が今回の不均衡シミュレーションで比較的安定していました。パッケージの仕様と既定値は変更していません。
4. **Figure 2 の潜在次元数を 5 から 4 に変更しました。** K=5 でランクは 4 なので、第 5 成分は数値的に不定でした。ARI、NMI、kNN 精度の変化は小さく、結論は変わりません(3 章)。
5. **Metadata-guided CCA は比較対象から除外しました。** 検討した結果、実装上の問題、正則化パラメータへの強い依存、計算コストが確認されたためです。結果とコードは保存しています(7.1)。
6. **Multi-block PLS の追加実験は行いません。** 対応するサンプルが必要で diagonal integration に直接使えず、カテゴリ集約行列に適用すると guided-PLS と等価になるためです(7.2)。
7. **計算コスト**は aggregated PCA が最小です。guided-PLS は v1.3.x の既定(thin QR)で 7,200 特徴量を 0.36 秒で処理します。v1.2.x までの既定だった full SVD は特徴量数の 3 乗で増え、同じ条件で 24 秒かかります。

## 2. 方針の決定事項(2026-12-09 著者決定)

| 項目 | 決定 | 本リポジトリでの反映 |
|---|---|---|
| Metadata-guided CCA | 改訂論文の比較対象から除外。追加実験とパッケージ側の不具合修正はしない。コード、計算結果、λ の感度解析は保存 | 掲載用の図と表から除外し、`plot/Figures/revision/archive_guided_cca/` に分離。コードは `src/revision/methods.R` に残す |
| Multi-block PLS | 追加実験なし。理由を Response to Reviewers で説明 | 7.2 と `revision_methods_formulation.md` 5 章に記録 |
| Metadata-aggregated PCA、同 (LS) | 比較対象として維持。guided-PLS が上回らなかった結果もそのまま採用 | 図表に掲載。他リポジトリ向けの仕様を `revision_methods_formulation.md` 3 章に記載 |
| メタデータの正規化 | 3 条件の比較結果を維持。パッケージの仕様と既定値は変更しない | 正規化版が実験側の変種であることを本書、定式化の文書、README に明記 |
| Figure 2 の潜在次元数 | 5 → 4 | `config/config.yaml` の `guidedpls_r: 4`。改訂前の図と結果は `plot/Figures/archive_fig2_k5/` |
| 再現性 | `evaluate.R` の k-means の seed を固定。README と CLAUDE.md を実装に合わせる。conda 環境の guidedPLS は v1.2.0 のまま | 3 章、11 章 |

## 3. 既存 Figure 2 の修正

**変更点**

| 項目 | 改訂前 | 改訂後 |
|---|---|---|
| 潜在次元数 `guidedpls_r`(guided-PLS と paired PLS に共通) | 5 | 4(= K−1) |
| `src/evaluate.R` の k-means | seed 未固定 | `set.seed(データセットの seed)` |
| シミュレーション条件、入力データ、比較条件 | — | 変更なし(5 クラス × 100、特徴量 500 / 400、ノイズ 0.2–0.8、seed 1–5、`pls_paired` と `guidedpls_{correct, partial, random}`) |

K=5 の cross-association 行列はカテゴリ方向の中心化でランクが 4 になり、第 5 成分の特異値は最大特異値の 1e-13 倍で、方向は数値的に不定でした。paired PLS も、クラス中心が張る空間は 4 次元なので同じ 4 成分に揃えています。

**影響**(ノイズ SD 0.8、X1 と X2 の平均、5 seed の平均)

| 条件 | 指標 | k=5、seed 未固定(改訂前) | k=5、seed 固定 | k=4、seed 固定(改訂後) |
|---|---|---|---|---|
| guided-PLS(correct) | ARI | 0.940 | 0.940 | 0.940 |
| | NMI | 0.931 | 0.931 | 0.930 |
| | kNN 精度 | 0.966 | 0.966 | 0.969 |
| | latent correlation | 0.485 | 0.485 | 0.590 |
| guided-PLS(partial) | ARI | 0.638 | 0.638 | 0.639 |
| | kNN 精度 | 0.777 | 0.777 | 0.793 |
| | latent correlation | 0.465 | 0.465 | 0.551 |
| guided-PLS(random) | ARI | 0.116 | 0.116 | 0.116 |
| | kNN 精度 | 0.233 | 0.233 | 0.234 |
| Paired PLS | ARI | 0.761 | 0.761 | 0.770 |
| | kNN 精度 | 0.902 | 0.902 | 0.902 |
| | latent correlation | 0.429 | 0.429 | 0.522 |

- **seed 固定の影響**は k-means を使う指標(ARI、NMI、silhouette)だけに出ます。correct と paired PLS では 0、partial で平均 6e-5 以下、random で平均 0.004 以下です。kNN 精度と latent correlation は決定的なので変わりません。
- **k=5 → 4 の影響**は、全ノイズ水準で ARI と NMI の平均が correct で ±0.001 以内、partial で ±0.005 以内、random で ±0.009 以内、paired PLS で +0.016 以内です。kNN 精度は correct で +0.003 以内、partial で −0.006 〜 +0.015 です。
- **latent correlation は全条件で約 0.1 上がります**(+0.04 〜 +0.12)。この指標は成分ごとの「真の潜在因子との最大相関」の平均なので、情報を持たない第 5 成分を除くと平均が上がります。silhouette も +0.01 〜 +0.06 上がります。
- 条件間の順位と Figure 2 の結論(正しいメタデータで paired PLS と同等以上、メタデータの品質が下がると低下、ランダムでチャンスレベル)は変わりません。

Figure 2 の値は、追加実験 D(`corruption`)の同じ seed 1–5 の値(guided-PLS の correct / partial / random と paired PLS、ARI、NMI、kNN 精度)と 1e-15 の精度で一致します。2 つのワークフローは別の版のパッケージを使っていますが、結果は同じです。

全ノイズ水準、全指標の比較は `plot/Figures/supplementary/Fig2_k5_vs_k4_comparison.csv` にあります。改訂前の図、集計表、seed ごとの指標は `plot/Figures/archive_fig2_k5/` に保存しています。

**確認の過程で分かったこと**

- 評価の設定:k-means(`centers` = 真のクラス数、`nstart = 20`、`iter.max = 100`)、kNN は k = 5、ユークリッド距離、多数決で、X1→X2 と X2→X1 の両方向の平均。潜在次元数の決定に評価ラベルは使っていません。
- guided-PLS のスコアの第 1–4 成分は、パッケージ v1.2.0 と v1.2.1 で 1e-8 以下の差で一致します(T10)。
- Reviewer 1 Minor 2(seed の明示)には、シミュレーションの seed は明示済みで、未固定だった評価の k-means も固定したと答えられます。

## 4. 実験条件と乱数 seed

| 実験 | データ | 変化させた要因 | ノイズ SD | seed |
|---|---|---|---|---|
| A1 `gran_fixed` | 真のクラス 20(階層 3→5→10→20)、各 30 サンプル、N=600、潜在次元 10 | メタデータの粒度 K = 3 / 5 / 10 / 20(データは共通) | 0.4, 0.8, 1.2 | 1–20 |
| A2 `gran_matched` | 真のクラス数 = K、N=600、潜在次元 10 | K = 3 / 5 / 10 / 20 | 0.4, 0.8, 1.2 | 1–20 |
| B/C `imbalance` | K=5、N=500、潜在次元 5 | クラスサイズ分布 5 種 × 正規化 3 種 | 0.4, 0.8, 1.2 | 1–20 |
| D `corruption` | 既存 `simulate_data.R` を同じ引数で再実行 | 誤ラベル率 0–0.8(0.1 刻み)、既存の correct / partial / random | 0.2, 0.4, 0.6, 0.8 | 1–20 |
| E `cost` | K=5、N=500、ノイズ 0.8 | 特徴量数 p1 = 500 / 1000 / 2000 / 4000(p2 = 0.8 p1) | 0.8 | 1–3 |

- 特徴量数は全実験で 500 / 400(E を除く)、クラス内の潜在 SD は 0.3、kNN の k は 5 で、既存と同じです。
- 不均衡のクラスサイズ:balanced (100×5)、moderate (180, 130, 95, 60, 35)、high (320, 100, 50, 20, 10)。`same` は両モダリティで同じ並び、`diff` は X2 が逆順です。
- seed はデータ生成の `set.seed(seed)` にそのまま使います。誤ラベルの生成は `set.seed(100000 + 1000·seed + 100·frac)` で、ノイズ水準によらず同じラベルになります。
- D の seed 1–5 × 4 ノイズ(20 データセット)は既存 `output/sim/` と完全一致することを確認しました。
- 手法間比較はすべて同一データセット上で行い、1 データセットの全手法を同じプロセスで実行しています。
- 潜在次元数は全手法共通で `min(k_max, K−1)`(`k_max` は潜在次元の 5 または 10)。参照の paired PLS も同じ規則で、Figure 2 と同じ 4 成分です。改訂前の Figure 2 の規則 `min(k_max, K)` の結果も全て表に残しています(列 `k_rule`)。
- BLAS は 1 スレッドに固定しました。
- 全 14,600 fit(うち guided-CCA 7,260)が正常終了し、欠損値はありません。guided-PLS のレプリカとパッケージの差は最大 2.3e-12 でした。
- 比較した手法:guided-PLS(`gpls`)、平方根正規化(`gpls_sqrt`)、平均正規化(`gpls_mean`)、Metadata-aggregated PCA(`aggpca`)、同 LS 射影(`aggpca_ls`)、参照の paired PLS(`pls_paired`、D のみ)。guided-CCA も同じデータで計算しましたが、掲載用の図表には含めていません(7.1)。

データセット一覧は `manifest_datasets.tsv`、ソフトウェアの版は `manifest_software.tsv` にあります。

## 5. 結果

以下、特記しない限りノイズ SD 0.8、`k = min(k_max, K−1)` の値です。他のノイズ水準でも傾向は同じで、補足図と表に載せています。

### 5.1 メタデータの粒度(A1、Figure R1)

真の 20 クラスを固定し、メタデータの粒度だけを変えた結果です。

**細かい 20 クラスに対する kNN label-transfer 精度**

| 手法 | K=3 (k=2) | K=5 (k=4) | K=10 (k=9) | K=20 (k=10) |
|---|---|---|---|---|
| guided-PLS | 0.424 [0.403, 0.446] | 0.664 [0.635, 0.692] | 0.831 [0.815, 0.847] | 0.958 [0.953, 0.964] |
| Aggregated PCA | 0.463 [0.442, 0.483] | 0.694 [0.664, 0.725] | 0.845 [0.826, 0.864] | 0.958 [0.951, 0.965] |
| Aggregated PCA (LS) | 0.464 [0.445, 0.483] | 0.698 [0.668, 0.729] | 0.855 [0.837, 0.873] | 0.967 [0.963, 0.972] |

- 粒度が細かいほど性能が上がります。ARI も同様です(guided-PLS で 0.29 → 0.52 → 0.71 → 0.85)。
- **粗い 5 クラス**に対する kNN 精度は、K=3 で 0.84、K≥5 で 0.99 以上です。メタデータより細かい構造は復元できませんが、メタデータと同じ粒度までは復元できます。
- aggregated PCA との対応のある差(aggregated PCA − guided-PLS)は K=3 で +0.038 [+0.028, +0.049]、K=5 で +0.031、K=10 で +0.014、K=20 で −0.001 です。K が小さいほど aggregated PCA が有利で、20 seed 中 19 で上回りました。
- mean 正規化は、カテゴリのサイズが等しい K=5 / 10 / 20 では guided-PLS と同じ結果です。K=3 はカテゴリのサイズが等しくないので値が少し違いますが、差は +0.004 [−0.009, +0.016] で有意ではありません。

**ランクと特異値**

| K | 理論上限 K−1 | 数値ランク(全 seed) | エントロピー有効ランク | Participation ratio |
|---|---|---|---|---|
| 3 | 2 | 2 | 1.92 | 1.59 |
| 5 | 4 | 4 | 3.41 | 2.17 |
| 10 | 9 | 9 | 5.69 | 2.32 |
| 20 | 19 | 19 | 9.03 | 2.35 |

- 数値ランクは 60 データセット全てで上限 K−1 に一致し、K 番目以降の特異値は最大特異値の 1e-15 倍です(Figure R1d)。
- 成分ごとの相関比 η²(真の 20 クラスに対する)は、K 番目の成分で急落します(K=5 の第 5 成分 0.08、K=10 の第 10 成分 0.04、それ以前は 0.46 以上)。**情報を持つ成分は最大 K−1 個**です。
- 階層的なデータでは特異値が上位に集中するため、有効ランクは K−1 より小さくなります(K=20 で約 9)。

### 5.2 カテゴリ数(A2、Figure S)

真のクラス数とカテゴリ数を同時に変えた場合、guided-PLS と aggregated PCA の kNN 精度は全条件で 0.98 以上でした。この設計では課題が易しすぎて手法差が出ません。K=20 で ARI が 0.93 前後に下がるのは、1 クラス 30 サンプルでの k-means の限界で、全手法に共通です。粒度の影響を見るには A1 の設計が必要でした。

### 5.3 クラスサイズ不均衡と正規化(B/C、Figure R2)

**kNN label-transfer の macro-F1**

| 手法 | Balanced | Moderate(同じ) | Moderate(逆順) | High(同じ) | High(逆順) |
|---|---|---|---|---|---|
| guided-PLS(非正規化) | 0.979 | 0.970 | 0.890 | 0.946 | 0.667 |
| guided-PLS(sqrt) | 0.979 | 0.978 | 0.962 | 0.986 | **0.816** |
| guided-PLS(mean) | 0.979 | 0.983 | 0.904 | 0.991 | 0.588 |
| Aggregated PCA | 0.985 | 0.988 | 0.926 | 0.994 | 0.632 |
| Aggregated PCA (LS) | 0.985 | 0.989 | 0.977 | 0.995 | **0.954** |

**正規化の影響**

- 均衡データでは 3 条件は数値的に同一です(定義どおり)。
- **両モダリティで同じ不均衡**:非正規化では少数クラスが落ちます。High(同じ)で、10 サンプルのクラスの per-class accuracy は X1→X2 方向で 0.65、他のクラスは 0.95 以上です。全体の accuracy は 0.984 なので、全体値だけでは見えません。sqrt と mean はどちらも 0.94 以上に回復します。ARI も 0.62 → 0.87(sqrt)→ 0.95(mean)と改善します。
- **モダリティ間で分布が逆転**:mean 正規化は非正規化より悪化します(macro-F1 0.588 対 0.667、差 −0.080 [−0.157, −0.002])。参照側で 10 サンプルしかないクラスの accuracy は 0.26–0.37 です。sqrt は +0.148 [+0.087, +0.209] の改善で、3 条件の中では最良でした。
- 特異値の偏りも正規化で緩和されます。High(同じ)の participation ratio は非正規化 1.22、sqrt 1.74、mean 2.51 で、非正規化では最大クラスがほぼ 1 成分を占有しています。

**Aggregated PCA との比較**

- Aggregated PCA の最小二乗射影は全条件で最も安定で、High(逆順)でも macro-F1 0.954、最悪クラスの accuracy 0.97 です。guided-PLS との差は +0.286 [+0.221, +0.352] です。
- 単位ノルム射影の aggregated PCA は mean 正規化の guided-PLS と同じ弱点を持ちます(High 逆順で 0.632)。違いを生むのは射影の方法で、カテゴリ重心をモダリティ間で一致させる最小二乗射影が効いています。
- High(逆順)のクラスタリング指標(ARI)は逆の傾向で、mean 正規化 guided-PLS が 0.954、aggregated PCA (LS) が 0.693 です。モダリティ内の構造とモダリティ間の対応とで、有利な手法が入れ替わります。

### 5.4 メタデータの品質(D、Figure R3)

**kNN label-transfer 精度**

| 手法 | Correct | 誤ラベル 30% | Partial(50%) | Random |
|---|---|---|---|---|
| guided-PLS | 0.979 [0.972, 0.986] | 0.912 [0.888, 0.936] | 0.802 [0.757, 0.847] | 0.215 [0.184, 0.246] |
| Aggregated PCA | 0.985 [0.980, 0.990] | 0.920 [0.900, 0.941] | 0.815 [0.775, 0.855] | 0.216 [0.181, 0.251] |
| Aggregated PCA (LS) | 0.985 [0.980, 0.990] | 0.925 [0.904, 0.946] | 0.817 [0.775, 0.860] | 0.217 [0.181, 0.252] |
| Paired PLS(参照、4 成分) | 0.931 [0.908, 0.953] | — | — | — |

- guided-PLS と aggregated PCA は**メタデータ品質への依存性がほぼ同じ**です。誤ラベル率 40% までは緩やかに低下し(0.98 → 0.87)、60% を超えると急落、ランダムでチャンスレベル(0.2)になります。
- aggregated PCA (LS) は全域でわずかに上です。差はノイズ 0.8 で +0.006(誤ラベル 0%)から +0.023(60%)、ノイズ 0.2–0.4 の誤ラベル 60% では +0.07〜+0.08 に広がります。
- 正しいメタデータでは、guided-PLS も aggregated PCA も paired PLS の参照を上回ります(ノイズ 0.8 で 0.98 対 0.93)。Figure 2 の主張は維持されます。
- `k=5` と `k=4` の差は guided-PLS では小さい(kNN 0.978 対 0.979)ものの、aggregated PCA (LS) は不定な第 5 成分で ARI が 0.970 から 0.765 に落ちます。成分数は K−1 までに制限する必要があり、Figure 2 もこれに合わせました(3 章)。

### 5.5 計算コスト(E、Figure R4)

fit のみの時間とプロセスのピーク RSS です。N=500、1 スレッド、3 回の平均です。guidedPLS v1.3.1 で 2026-12-22 に測り直した値です(`docs/v131_migration.md` 5 章)。

| 手法 | 900 特徴量 | 1,800 | 3,600 | 7,200 | 7,200 でのピーク RSS |
|---|---|---|---|---|---|
| Aggregated PCA(`aggrPCA`) | 0.008 s | 0.012 s | 0.020 s | 0.035 s | 197 MB |
| guided-PLS(thin QR、v1.3.x の既定) | 0.043 s | 0.061 s | 0.19 s | 0.36 s | 279 MB |
| guided-PLS(切断 SVD、`solver="irlba"`) | 0.052 s | 0.091 s | 0.43 s | 1.1 s | 376 MB |
| guided-PLS(full SVD、`solver="svd"`。v1.2.x までの既定) | 0.075 s | 0.43 s | 2.8 s | 24 s | 642 MB |

- カテゴリ数 K は計算時間にほぼ影響しません。
- full SVD は p1 × p2 行列を分解するため特徴量数の 3 乗で増えます。thin QR はこの行列を作らず、K × K の小さな行列の SVD だけで同じ厳密解を得ます。7,200 特徴量で 65 倍速く、ピーク RSS は 57% 小さくなります。900 特徴量では 1.7 倍で、ピーク RSS は変わりません。
- aggregated PCA は K × (p1+p2) 行列の SVD だけなので最も軽いです。
- 12/08 に v1.2.1 で測った値は full SVD 0.17 / 1.2 / 7.9 / 69 秒、切断 SVD 0.11 / 0.28 / 0.71 / 1.7 秒、aggregated PCA 0.08 / 0.08 / 0.11 / 0.19 秒でした(`cost_summary_v1.2.1_reference.tsv`)。他の計算と並走していた日の計測で、上の表とは比べられません。7.1 の guided-CCA の計算コストはこの日の計測です。

## 6. guided-PLS が優位な条件、優位でない条件

**優位、または同等**

- 正しいメタデータがあれば、対応のあるサンプルを使う paired PLS と同等以上(5.4)。
- 均衡データでは aggregated PCA とほぼ同等(kNN 精度の差 0.01 未満)。
- 逆順の不均衡でのクラスタリング指標(ARI)は、mean 正規化 guided-PLS が aggregated PCA (LS) を上回る(0.954 対 0.693)。ただし mean 正規化は実験側の変種で、パッケージの標準動作ではありません。
- 計算コストは既定の設定(thin QR)で aggregated PCA に次いで小さい。

**優位でない**

- **Aggregated PCA (LS) に対する優位性は、kNN 精度、macro-F1、ARI のどの条件でも確認できませんでした**(標準の guided-PLS が有意に上の条件は 0)。均衡データでは同等、K が小さいときと不均衡のときは aggregated PCA が上です。単位ノルム射影の aggregated PCA に対しては、逆順の不均衡の 3 条件(High 逆順のノイズ 0.8 と 1.2、Moderate 逆順のノイズ 1.2)でだけ、標準の guided-PLS の kNN 精度が有意に上でした。条件数の内訳は `docs/revision_summary.md` 5.1 にあります。
- メタデータより細かい構造は復元できません(K=3 で 20 クラスの kNN 精度 0.42)。
- 非正規化(パッケージの標準動作)のままだと少数クラスの性能が落ちます。
- モダリティ間でクラス分布が大きく異なる場合、cross-modal の label transfer はどの正規化でも低下します(最良の sqrt で macro-F1 0.82)。
- メタデータがランダムなら整合は得られません(全手法共通)。

**解釈上の注意**

このシミュレーションは「クラス中心+等方的なノイズ」という単純な生成モデルで、クラス平均が十分統計量に近い設定です。aggregated PCA に有利な設計であり、実データ(特徴量ごとにスケールが違う、クラス内構造がある、疎である)で同じ結論になるとは限りません。実データでの比較は他のベンチマークリポジトリで行います。

## 7. 検討したが採用しなかった手法

### 7.1 Metadata-guided CCA(比較対象から除外)

**判断**:改訂論文の比較対象に含めません。Response to Reviewers では、実際に検討したものの、以下の理由で採用しなかったと説明する予定です。Reviewer 2 は Metadata-guided CCA を比較候補として例示しているだけで、必須の要求ではありません。また、diagonal integration に対応する guided-CCA は標準的な CCA をそのまま適用したものではなく、独自に定式化した派生手法です。

**根拠**(数値は `plot/Figures/revision/archive_guided_cca/` の表と図)

| 理由 | 確認した事実 |
|---|---|
| 実装上の問題 | パッケージ v1.2.0 の `guidedPLS(sumcor=TRUE)` は実行時エラーで停止する(一般化固有値問題の解が複素型で返る)。v1.2.1 は動くが、±ρ の固有値対を両方選ぶため k 成分に独立な方向が ⌈k/2⌉ 個しかなく、対の片方はモダリティ間で符号が反転する。その結果、kNN label-transfer 精度は全条件でチャンスレベル(5 クラスで 0.200、20 クラスで 0.050) |
| 高次元での正則化パラメータへの強い依存 | n ≈ p では共分散行列がほぼ特異(最小固有値 1e-17 程度)。固有値選択を直した実験側の版でも、kNN 精度(正しいメタデータ / 誤ラベル 30% / 50%)は λ によって大きく変わる:λ=1e-6(既定)で 0.734 / 0.513 / 0.338、λ=0.01 で 1.000 / 0.662 / 0.407、λ=1 で 0.997 / 0.781 / 0.536、λ=100 で 0.985 / 0.921 / 0.807(guided-PLS は 0.979 / 0.912 / 0.802)。正しいメタデータでは小さい λ が良く、誤ラベルがあると大きい λ が必要で、評価ラベルなしに選べる単一の λ がない。λ→∞ では PLS に近づき、λ=100 の曲線は guided-PLS とほぼ同じになる |
| 計算コスト | 7,200 特徴量、N=500 で、パッケージ版は 526 秒・ピーク 4.2 GB、実験側の版は 99 秒・0.87 GB。guided-PLS(切断 SVD)は 1.7 秒・0.36 GB、aggregated PCA は 0.19 秒・0.23 GB(いずれも 12/08 の v1.2.1 での同日計測。現行の計算コスト図の値ではない) |

**保存しているもの**

- コード:`src/revision/methods.R` の `fit_gcca_pkg()`、`fit_gcca_pos()`。極小テスト T7、T8。ワークフローは guided-CCA も計算する。
- 結果:`plot/Figures/revision/archive_guided_cca/tables/`(guided-CCA の行だけを集めた集計表)、同フォルダの図(guided-CCA を含む版の Figure R1–R4、補足図、λ の感度 `FigS_cca_lambda`)。
- 定式化:`revision_methods_formulation.md` 4 章。

追加実験とパッケージ側の不具合修正は行いません。

### 7.2 Multi-block PLS(追加実験なし)

**判断**:追加実験は行わず、理由を Response to Reviewers で説明する予定です。

**理由**

1. 標準的な Multi-block PLS は、全ブロックで対応する観測サンプルを必要とします。diagonal integration ではサンプルがモダリティ間で対応しないため、直接は適用できません。
2. メタデータで集約した 2 つの行列(K 行)に PLS-SVD を適用する場合、中心化と重み付けの条件によっては guided-PLS と数学的に等価になります。具体的には、guided-PLS は「行標準化したデータをカテゴリ和で集約し、特徴量ごとにカテゴリ方向で中心化して SD で割った 2 つの行列」への PLS-SVD と一致します(`revision_methods_formulation.md` 5 章)。集約をカテゴリ平均にしたものは、本実験の mean 正規化 guided-PLS です。

したがって、この比較は guided-PLS 自身またはその正規化変種との比較になり、独立したベースラインになりません。対応のあるサンプルを使う 2 ブロック PLS は、参照(paired PLS)として Figure 2 と Figure R3 に含めています。

## 8. Metadata-aggregated PCA を他のリポジトリで使うための仕様

数式、中心化、スケーリング、潜在次元数、最小二乗射影の方法は `revision_methods_formulation.md` の 3 章(3.1–3.4)にまとめました。要点だけ再掲します。

| 項目 | 仕様 |
|---|---|
| 実装 | `src/revision/methods.R` の `fit_aggpca(X1, X2, Y1, Y2, k, proj)`。`proj = "unit"` が Metadata-aggregated PCA、`proj = "ls"` が同 (LS) |
| 入力 | guided-PLS と同じ `X1`, `X2`(サンプル × 特徴量)と one-hot の `Y1`, `Y2`(カテゴリの列順を揃える) |
| 集約と中心化 | カテゴリ平均を計算し、カテゴリ平均の単純平均で中心化(サンプル平均ではない) |
| スケーリング | モダリティごとに Frobenius ノルムで割る。特徴量ごとの標準化はしない |
| 分解 | `[B1 B2]`(K × (p1+p2))の SVD。右特異ベクトルを `L1`, `L2` に分割 |
| 潜在次元数 | `min(k_max, K−1)`。評価ラベルは使わない |
| 射影 | サンプルを同じ平均とノルムで変換してから、単位ノルムの loading(`unit`)または `L (LᵀL)⁻¹`(`ls`)を掛ける。`LᵀL` は k を決めてから計算 |
| 実データでの注意 | 共通カテゴリに絞ってから渡す。疎行列は密にせず射影後に平均分を引く |
| 確認 | T6(LS 射影で両モダリティのカテゴリ重心が一致) |

## 9. 査読コメントとの対応

| コメント | 対応する実験・資料 | 使える結果 |
|---|---|---|
| R1 Major 1(導出) | `revision_methods_formulation.md` 1 章 | パッケージの実際の計算手順と要素ごとの定義。導出自体は原稿側の作業 |
| R1 Major 2(スコアの定義) | 同 1 章 手順 7 | サンプル単位スコアは $Z_m = X_m W_m$。パッケージの `scoreX1/2` がこれに当たる |
| R1 Major 4(kNN とクラスタリング) | 同 7 章、本書 3 章 | k-means(nstart 20、seed 固定)、kNN k=5、両方向の平均 |
| R1 Major 6、R3(Seurat との比較) | 5.5、Figure R4 | 特徴量対応が不要で軽量という位置づけの根拠(既定の thin QR で 7,200 特徴量 0.36 秒。12/08 の v1.2.1 では切断 SVD で 7,200 特徴量 1.7 秒) |
| **R1 Major 7(粒度と不均衡)** | A1、A2、B/C。Figure R1、R2 | ランクはちょうど K−1。有効成分数は K−1 まで。不均衡では少数クラスが落ち、実験側の sqrt 正規化で緩和 |
| R1 Minor 2(seed) | 本書 3、4 章、`manifest_*.tsv` | 全実験の seed を記録。評価の k-means も固定(Figure 2 を含む) |
| **R2 Major 1(cross-association の定義、クラスサイズ)** | `revision_methods_formulation.md` 1–2 章、B/C、Figure R2 | 要素ごとの定義。重みは $n_{1k} n_{2k}$ で非正規化。不均衡時の偏りを定量化。正規化 3 条件の比較 |
| **R2 Major 3(メタデータのみのベースライン)** | A–D 全実験。Figure R1–R3 | Metadata-aggregated PCA と同一データで比較。**guided-PLS は aggregated PCA を上回らない**(そのまま報告) |
| R2 Major 3(guided CCA) | 7.1、`archive_guided_cca/` | 検討したが採用しなかった理由(実装上の問題、正則化への依存、計算コスト)。図表には含めない |
| R2 / R3(Multi-block PLS などの多ブロック手法) | 7.2、`revision_methods_formulation.md` 5 章 | 対応サンプルが必要で直接適用できない。集約行列に適用すると guided-PLS と等価 |
| R2 Major 5(指標の定義) | `revision_methods_formulation.md` 7 章 | kNN の k と方向、ARI / NMI の定義 |
| R3(誤差棒、p 値) | 全 Figure、`paired_differences.tsv` | 20 seed の 95% CI、対応のある差、paired t と Wilcoxon(BH 補正) |
| R3(計算上の利点) | E。Figure R4 | 時間とピークメモリ |
| (自主的な修正) | 3 章 | Figure 2 の潜在次元数を K−1 = 4 に修正 |

このリポジトリでは扱えないコメント:R1 Major 3(空間アライメントの写像)、R1 Major 5 と R2 Major 5 後半(factor specificity などの定義)、R2 Major 2(ドナー分割)、R2 Major 4(Pamona)、R3(JIVE、MOCSS などとの比較、Fig 3–5 の統計)、R1 Minor 1(typo)。

## 10. 原稿執筆時の参照先

**Figure**

| 内容 | ファイル(PDF と PNG) | 対応する本書の節 |
|---|---|---|
| Figure 2(k=4 に修正済み) | `plot/Figures/main/Fig2A_latent_scatter`、`Fig2B_metric_bars`、`Fig2C_noise_sweep`、凡例 `Fig2A_legend`、`Fig2_legend_methods` | 3 |
| メタデータの粒度とランク | `plot/Figures/revision/FigR1_granularity` | 5.1 |
| クラスサイズ不均衡 × 正規化、クラスごとの精度 | `plot/Figures/revision/FigR2_imbalance` | 5.3 |
| メタデータの品質 | `plot/Figures/revision/FigR3_metadata_quality` | 5.4 |
| 計算コスト | `plot/Figures/revision/FigR4_cost` | 5.5 |
| 補足:粒度の全ノイズ水準、A2、不均衡の全ノイズ水準 | `plot/Figures/revision/FigS_granularity_fixed_knn_acc`、`FigS_granularity_fixed_ARI`、`FigS_granularity_matched`、`FigS_imbalance_all_noise` | 5.1–5.3 |

**集計表**(`plot/Figures/revision/tables/`、guided-CCA を含まない)

| 内容 | ファイル | 主な列 |
|---|---|---|
| 平均、SD、95% CI | `summary.tsv` | `exp`, `scenario`, `noise`, `variant`, `K_meta`, `method`, `k_rule`, `truth_level`, `metric`, `mean`, `ci_lo`, `ci_hi` |
| guided-PLS との対応のある差と検定 | `paired_differences.tsv` | `mean_diff`(手法 − guided-PLS), `ci_lo`, `ci_hi`, `p_t`, `p_wilcoxon`, `p_t_BH`, `p_wilcoxon_BH`, `n_better`, `n_worse` |
| seed ごとの主要指標 | `metrics_per_seed.tsv.gz` | 再解析用 |
| クラスごとの精度(不均衡) | `perclass_summary.tsv` | `class`, `direction`, `n_source`, `n_target`, recall の平均と CI |
| 特異値、ランク、成分 | `spectrum_summary.tsv`、`rank_summary.tsv`、`components_summary.tsv` | |
| 計算コスト | `cost_summary.tsv`(プロセス単位)、`fit_cost_summary.tsv`(本実験内) | |
| 条件、seed、ソフトウェア | `manifest_datasets.tsv`、`manifest_design.tsv`、`manifest_software.tsv` | |
| Figure 2 の数値 | `plot/Figures/supplementary/Fig2_summary_table.csv`、`Fig2_k5_vs_k4_comparison.csv` | |

本文の表を `summary.tsv` から引くときの絞り込み:`k_rule == "Km1"`、`noise == 0.8`。粒度は `exp == "gran_fixed"` で `truth_level`(`L20` など)と `K_meta`、不均衡は `exp == "imbalance"` と `scenario`、メタデータ品質は `exp == "corruption"` と `variant`(`correct`、`frac0.30`、`partial`、`random`)。

**数式**(`docs/revision_methods_formulation.md`)

| 内容 | 章 |
|---|---|
| 記法(原稿の記法との対応) | 0 |
| guided-PLS の計算手順、cross-association 行列の要素ごとの定義、ランク、クラスサイズの寄与、潜在次元数 | 1 |
| 正規化 3 条件の定義と重み | 2 |
| Metadata-aggregated PCA と LS 射影 | 3 |
| guided-CCA(記録) | 4 |
| Multi-block PLS との等価性 | 5 |
| 評価指標 | 7 |

**実装コード**

| 内容 | 場所 |
|---|---|
| Figure 2 のワークフロー | `workflow/Snakefile`、`config/config.yaml`、`src/{simulate_data,run_guidedpls,run_pls_paired,evaluate,plot_figure2,compare_fig2_k}.R` |
| 追加実験のワークフロー | `workflow/Snakefile_revision`、`workflow/revision_*.smk`、`config/config_revision.yaml` |
| 手法(guided-PLS、正規化変種、aggregated PCA、paired PLS、guided-CCA) | `src/revision/methods.R` |
| 評価指標 | `src/revision/common.R`、`src/revision/evaluate_revision.R` |
| 統計要約、図 | `src/revision/summarize_revision.R`、`src/revision/plot_revision.R` |
| 極小テスト | `src/revision/test_tiny.R`(T1–T10) |

## 11. 再現方法と使用バージョン

```bash
# Figure 2(約 1 分、8 コア)
snakemake -s workflow/Snakefile --cores 8 -p

# 追加実験(約 30 分、20 コア。output/revision/ に約 4 GB)
snakemake -s workflow/Snakefile_revision --cores 16 -p
```

| 結果 | guidedPLS | 入手元 |
|---|---|---|
| Figure 2 の guided-PLS、追加実験の `gpls` / `aggpca` / `aggpca_ls`(`k_rule = "Km1"`)、計算コスト | v1.3.1(commit `e6c1678`) | コンテナ `ghcr.io/rikenbit/guidedpls:e6c1678`(`--use-singularity`)。付けない場合は専用ライブラリ `output/v131/Rlib` |
| 追加実験のそれ以外(`gpls_sqrt`、`gpls_mean`、`pls_paired`、`k_rule = "K"`、特異値とランクの表、guided-CCA) | v1.2.1(commit `ab5a14e`)、iTensor v1.0.8(commit `9d33b60`)。2026-12-08 の結果を再利用 | `output/revision/Rlib` |
| Figure 2 の paired PLS | 使わない(base R)。2026-12-09 の結果を再利用 | conda 環境 `r-guidedpls`(R 4.5.1) |

- conda 環境の guidedPLS は v1.2.0 のままで、評価、集計、図にだけ使っています。
- v1.3.1 での再実行の方法、旧結果との照合、実行環境は `docs/v131_migration.md` にあります。上のコマンドには `--use-singularity` などのオプションが必要です。
- 12/08 の実行で v1.2.1 を使った理由は、guided-CCA(`sumcor=TRUE`)が v1.2.0 でエラーになるためです。
- 追加実験は BLAS 1 スレッド固定です。版の記録は `plot/Figures/revision/tables/manifest_software.tsv` にあります。
- Figure 2 と追加実験の D(`corruption`)は同じ `src/simulate_data.R` を同じ引数で使い、seed 1–5 のデータは完全に一致します。
- `--config`、`--forcerun`、`--rerun-triggers` のように複数の値を取るフラグは、後ろに書いたターゲットを引数として取り込みます。ターゲットを先に書いてください。
- 中間ファイル(`output/`)は version 管理外です。図と集計表は commit 済みです。`output/revision/` などの旧結果は現在の表の入力なので、削除しないでください。

## 12. 成果物

| 種類 | 場所 |
|---|---|
| Figure 2(改訂後) | `plot/Figures/main/`、`plot/Figures/supplementary/` |
| Figure 2(改訂前、保存用) | `plot/Figures/archive_fig2_k5/` |
| 追加実験の主図と補足図 | `plot/Figures/revision/FigR1–R4`、`FigS_*` |
| 追加実験の集計表 | `plot/Figures/revision/tables/` |
| guided-CCA の結果(保存用) | `plot/Figures/revision/archive_guided_cca/` |
| ワークフローと実装 | 10 章の表 |
| 文書 | 本書、`docs/revision_methods_formulation.md`、`README.md`、`CLAUDE.md` |

## 13. 制約

- 生成モデルが単純で、aggregated PCA に有利です(6 章)。
- guided-PLS の正規化 3 条件はパッケージのレプリカ(`fit_gpls_core()`)で計算しています。非正規化のレプリカがパッケージと一致することは全 fit で確認済みです。平方根正規化と平均正規化は現行パッケージでは実行できません(Y を正規化して渡しても、内部の行標準化で打ち消されます)。
- R のヒープ使用量(`fit_cost_summary.tsv`)は同一プロセス内の測定で、手法間の厳密な比較には E のプロセス単位の RSS を使ってください。
- kNN 精度は各モダリティのスコアをそのまま使ったユークリッド距離です。スコアのスケーリングは手法ごとの定義に従っており、後処理での揃え直しはしていません。
- `paired_differences.tsv` の BH 補正は、掲載用の表では guided-CCA を除いた比較の中で行っています。

## 14. 最終確認と残課題

**最終確認(2026-12-09)**

| 確認項目 | 結果 |
|---|---|
| 極小テスト T1–T10(`src/revision/test_tiny.R`) | 22 項目すべて合格。T10 は Figure 2 の新しい成分数(4)に合わせて更新 |
| Figure 2 のワークフロー(`workflow/Snakefile`) | 全 163 ステップ正常終了。スコアは 4 成分 |
| 追加実験のワークフロー(`workflow/Snakefile_revision`) | 集計表と図を再生成。エラーなし。dry-run で未実行のジョブなし |
| 本書の表と集計表の一致 | 5.1、5.3、5.4、5.5 の表の値を `summary.tsv`、`cost_summary.tsv` から再計算して照合し、一致 |
| Figure 2 の集計表と元データの一致 | `Fig2_summary_table.csv` の 880 行が `output/evaluation/metrics.csv` と一致(差 0) |
| Figure 2 と追加実験 D の一致 | seed 1–5 の 4 条件で最大差 1e-15 |
| 掲載用の表に guided-CCA が含まれないこと | 全表で確認。guided-CCA の 13,050 行(summary)は `archive_guided_cca/tables/` に分離 |
| 12/08 の計算結果との一致 | 生の集計表 6 種のうち、変わったのは paired PLS(`Km1`)の行だけ。それ以外の差は 0 |
| 再現性 | 12 データセットを fit からやり直し、評価指標が 12/08 の結果と完全に一致(差 0) |

**今回の最終修正で再計算した範囲**

- Figure 2:全条件を再計算(k=5・seed 固定、k=4・seed 固定の 2 回)。
- 追加実験:fit のコードは変えていないので、14,600 fit は 12/08 の結果をそのまま使っています。変更は 1 点だけで、Figure R3 の paired PLS 参照を Figure 2 と同じ 4 成分に揃えました(5 成分では kNN 精度 0.933、4 成分で 0.931)。これは既存の 5 成分のスコアの先頭 4 列を使う処理で、D の 80 データセットを再評価しました。2 データセットを変更後のコードで fit からやり直し、同じスコアになることを確認しています。
- 作業中に、ワークフローの一部(10 データセットの fit と計算コスト測定 2 件)を誤って再実行しかけて中断しました。fit は再計算して 12/08 と同じ評価値になることを確認し、計算時間の記録は 12/08 の測定値に戻しています。サーバーが混んだ状態で測り直した時間は、どの表にも入っていません。

**残課題**

このリポジトリで残っている作業はありません。以下は原稿側、または他のリポジトリの作業です。

- 原稿の改訂と Response to Reviewers の執筆(9 章の対応表、7 章の説明、10 章の参照先を使用)。
- Figure 2 の差し替えに伴う本文の数値の更新(latent correlation は約 0.1 上がっています)。
- 実データでの Metadata-aggregated PCA との比較(他のベンチマークリポジトリ)。
- 正規化オプションのパッケージへの追加は行わない方針です。原稿で正規化の結果に触れる場合は、実験側の変種であることを書く必要があります。
