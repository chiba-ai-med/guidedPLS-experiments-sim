# Revision 追加実験:数学的定式化と実装

Major Revision 用の追加シミュレーション(`workflow/Snakefile_revision`)で使った手法の定式化と、対応する実装の説明です。結果は `docs/revision_simulation_summary.md` にあります。

## 0. 記法

行列の向きは **guidedPLS パッケージに合わせます**(原稿の記法の転置)。

| 記号 | 次元 | 意味 |
|---|---|---|
| $X_m$ | $n_m \times p_m$ | モダリティ $m \in \{1,2\}$ のデータ(行=サンプル、列=特徴量) |
| $Y_m$ | $n_m \times K$ | メタデータの one-hot 行列 |
| $n_{mk}$ | — | モダリティ $m$ におけるカテゴリ $k$ のサンプル数、$D_m = \mathrm{diag}(n_{m1},\dots,n_{mK})$ |
| $W_m$ | $p_m \times d$ | loading |
| $Z_m$ | $n_m \times d$ | **サンプル単位**のスコア |

原稿は $X_m \in \mathbb{R}^{\text{features} \times \text{samples}}$ と書いているので、原稿の $X_1 Y_1 Y_2^\top X_2^\top$ は本書の $X_1^\top Y_1 Y_2^\top X_2$ に対応します。

## 1. guided-PLS(パッケージの実際の計算)

`guidedPLS::guidedPLS()`(dense path、`sumcor=FALSE`)は次の順で計算します(`.initguidedPLS` を確認)。

1. **X の行標準化**:各サンプル(行)を特徴量方向に平均 0・分散 1 にする。$\tilde X_m$。
2. **Y の行標準化**:各行を平均 0・分散 1 にする。one-hot では全行で同じ定数になり、$\tilde Y_m = (Y_m - \tfrac1K \mathbf 1\mathbf 1^\top)/s_K$。
3. **カテゴリ集約**:$G_m = \tilde Y_m^\top \tilde X_m \in \mathbb{R}^{K \times p_m}$。第 $k$ 行は $(S_{mk} - \tfrac1K T_m)/s_K$。ここで $S_{mk} = \sum_{i \in k} \tilde x_{mi}$ は**カテゴリ和**、$T_m$ は全サンプルの和。
4. **特徴量ごとの標準化**:$G_m$ の各列を $K$ カテゴリ方向に平均 0・分散 1 にする。$\bar G_m$。
5. **cross-association 行列**:$M = \bar G_1^\top \bar G_2 \in \mathbb{R}^{p_1 \times p_2}$。
6. **SVD**:$M = U \Sigma V^\top$、$W_1 = U_{[:,1:d]}$、$W_2 = V_{[:,1:d]}$。
7. **サンプル単位スコア**:$Z_1 = X_1 W_1$、$Z_2 = X_2 W_2$(射影には標準化前の $X_m$ を使う)。

要素ごとに書くと、手順 4 のスケーリングを $c_{mj}$(特徴量 $j$ の列 SD)として

$$
M_{jl} \;=\; \frac{1}{c_{1j} c_{2l}} \sum_{k=1}^{K} \bigl(S_{1k,j} - \bar S_{1,j}\bigr)\bigl(S_{2k,l} - \bar S_{2,l}\bigr),
\qquad S_{mk,j} = \sum_{i:\,y_{mi}=k} \tilde x_{mi,j} .
$$

つまり $M$ は「同じラベルを持つサンプル対についての特徴量の積の和」をカテゴリ方向に中心化したものです(Reviewer 2 の指摘どおり、通常の意味の共分散ではありません)。

### 1.1 ランク

手順 4 の中心化により $\bar G_m$ の行和は 0 なので

$$\mathrm{rank}(M) \le \min(K-1,\; p_1,\; p_2).$$

意味のある成分は最大 $K-1$ 個です。パッケージは $k \le K$ まで受け付けますが、第 $K$ 成分の特異値は数値的に 0 で、方向は不定です。

### 1.2 クラスサイズの寄与

$S_{mk} = n_{mk}\,\mu_{mk}$($\mu_{mk}$ はカテゴリ平均)なので、カテゴリ $k$ は $M$ に $n_{1k} n_{2k}$ に比例する重みで寄与します。**現在の実装はクラスサイズで正規化していません。** 手順 4 は特徴量方向のスケーリングで、カテゴリ間の重みは変えません。

### 1.3 潜在次元数

既存実験は `k = min(guidedpls_r, ncol(Y))`(= 5)です。追加実験では全手法共通で次の 2 つを併記します。どちらも評価ラベルを使いません。

- `Km1`:$d = \min(k_{\max}, K-1)$(ランク上限に合わせる。主解析)
- `K`:$d = \min(k_{\max}, K)$(既存 Figure 2 の規則)

$k_{\max}$ は既存の `guidedpls_r` と同じく、シミュレーションの潜在次元(5 または 10)に固定しています。

## 2. メタデータ行列の正規化

手順 3 のカテゴリ和を $n_{mk}^{a}$ で割ります。

$$G_m^{(a)} = D_m^{-a}\, Y_m^\top \tilde X_m, \qquad a \in \{0,\ \tfrac12,\ 1\}$$

| 条件 | $a$ | 第 $k$ 行 | カテゴリ $k$ の $M$ への重み | 解釈 |
|---|---|---|---|---|
| Unnormalized(既存) | 0 | $n_{mk}\mu_{mk}$ | $n_{1k} n_{2k}$ | サンプル対の数に比例。大きいカテゴリが支配 |
| Square-root | 1/2 | $\sqrt{n_{mk}}\,\mu_{mk}$ | $\sqrt{n_{1k} n_{2k}}$ | $Y D^{-1/2}$ は列直交($Y D^{-1} Y^\top$ は射影行列)。重みはサンプル数の幾何平均 |
| Mean | 1 | $\mu_{mk}$ | 1 | 全カテゴリを等重み。少数カテゴリの平均は推定分散 $\propto 1/n_{mk}$ が大きい |

その後の手順 4–7 は共通です。均衡データ($n_{mk}$ が一定)では 3 条件は完全に一致します。

### 2.1 パッケージに正規化した Y を渡しても効かない

パッケージは手順 2 で Y を**行方向**に標準化します。one-hot の列を $n_k^{a}$ で割った行列は、各行に非ゼロ要素が 1 つだけあり、行標準化はその大きさを打ち消します。したがって $Y D^{-a}$ を渡しても結果は $Y$ を渡した場合と同一です(不均衡データで差 $10^{-15}$、`test_tiny.R` T2)。

このため正規化の比較は、手順 1–7 を実験コード側で再現した `fit_gpls_core()`(`src/revision/methods.R`)で行いました。$a=0$ のレプリカがパッケージと一致することは、極小テスト(T1)と本実験の全 fit(`fit_stats.tsv` の `replica_maxdiff`)で確認しています。パッケージ本体は変更していません。

## 3. Metadata-aggregated PCA

1. カテゴリ平均 $A_m = D_m^{-1} Y_m^\top X_m \in \mathbb{R}^{K \times p_m}$。
2. カテゴリ方向の中心化:$\mu_m = \tfrac1K \sum_k A_{m,k\cdot}$、$A_m^c = A_m - \mathbf 1 \mu_m^\top$(カテゴリ平均の単純平均を引くので、少数カテゴリも等重み)。
3. ブロックスケーリング:$b_m = \lVert A_m^c \rVert_F$、$B_m = A_m^c / b_m$。モダリティ間のスケール差と特徴量数の差($p_1 \ne p_2$)を除き、各ブロックの全分散を 1 に揃えます。
4. 連結して SVD:$B = [B_1\ B_2] \in \mathbb{R}^{K \times (p_1+p_2)}$、$B = V S L^\top$。
5. loading を分割:$L = \begin{bmatrix} L_1 \\ L_2 \end{bmatrix}$、$L_m \in \mathbb{R}^{p_m \times d}$。
6. サンプルを同じ変換 $\tilde X_m = (X_m - \mathbf 1\mu_m^\top)/b_m$ のあと射影。射影は 2 通り実装しました。

| 手法名 | 射影 | 性質 |
|---|---|---|
| `aggpca` | $Z_m = \tilde X_m L_m\,\mathrm{diag}(1/\lVert l_{mj}\rVert)$ | 依頼の手順 6 そのまま。ブロックに分割した loading は単位ノルムでないので列ごとに正規化 |
| `aggpca_ls` | $Z_m = \tilde X_m L_m (L_m^\top L_m)^{-1}$ | 最小二乗射影。$B_m = V S L_m^\top$ より $B_m L_m (L_m^\top L_m)^{-1} = V S$ なので、**両モダリティのカテゴリ重心が同じ座標 $VS$ に厳密に一致**する |

`aggpca` では $L_1$ と $L_2$ の列が各ブロック内で直交しないため、カテゴリ重心は $V S L_m^\top L_m$ に写り、モダリティ間でずれます。`aggpca_ls` はこのずれを取り除きます(T6 で重心の一致を確認)。

ランクは guided-PLS と同じく $K-1$ が上限です。潜在次元数は guided-PLS と同じ規則を使います。

### 3.1 guided-PLS との関係

$d = K-1$ のとき、mean 正規化 guided-PLS と aggregated PCA はどちらもカテゴリ平均の張る部分空間にサンプルを射影します(guided-PLS は手順 1 と 4 の標準化が入る分だけ異なる)。違いは部分空間内の座標の取り方で、guided-PLS は $A_1^{\top} A_2$ の SVD(モダリティ間の共分散を最大化する直交 loading)、aggregated PCA は $[A_1\ A_2]$ の SVD(両ブロックの分散を同時に説明する共通のカテゴリスコア $V$)です。

## 4. Metadata-guided CCA

パッケージの `guidedPLS(sumcor=TRUE, lambda=1e-6)` が該当します。行中心化した $X_m^c$、$Y_m^c$ を使い、

$$
C_{12} = \frac{X_1^{c\top} Y_1^c\, Y_2^{c\top} X_2^c}{n_1 n_2},\qquad
D_{mm} = \frac{X_m^{c\top} X_m^c}{n_m} + \lambda I,
$$

$$
\begin{bmatrix} 0 & C_{12} \\ C_{12}^\top & 0 \end{bmatrix} w
= \rho \begin{bmatrix} D_{11} & 0 \\ 0 & D_{22} \end{bmatrix} w ,
\qquad w = \begin{bmatrix} w_1 \\ w_2 \end{bmatrix}
$$

を解き、$|\rho|$ の上位 $k$ 個を取り、$w_1$、$w_2$ をそれぞれ単位ノルムに正規化して $Z_m = X_m W_m$ とします。$C_{12}$ は guided-PLS と同じくカテゴリ和ベース(非正規化)で、ランクは $K-1$ 以下です。

### 4.1 パッケージ実装について確認した点

1. **v1.2.0(conda 環境に導入済み)では実行時エラー**:`geigen::geigen(symmetric=FALSE)` が複素型を返し、`norm1 > 0` の比較で停止します。upstream の v1.2.1(`ab5a14e`)で `iTensor::geigen` に置き換えられ、動作します。追加実験は v1.2.1 を `output/revision/Rlib` に固定 SHA で導入して使いました(conda 環境は未変更)。guided-PLS 本体の出力は v1.2.1 でも既存スコアと一致します(T10)。
2. **固有値が ±ρ の対で現れる**:上のブロック行列の固有値は $\pm\rho_j$ で、$-\rho_j$ の固有ベクトルは $(w_1, -w_2)$ です。パッケージは $|\rho|$ の上位 $k$ 個を取るため、
   - $k$ 成分に含まれる独立な方向は $\lceil k/2 \rceil$ 個だけ、
   - 対の片方はモダリティ間で符号が反転している(X1 側は同じ列、X2 側は符号が逆の列)。

   後者はモダリティ間の距離計算(kNN label transfer)を壊します。v1.2.1 でも同じです(T7)。
3. **$n \approx p$ での特異性**:$D_{mm}$ の最小固有値は $10^{-17}$ 程度で、既定の $\lambda = 10^{-6}$ ではほぼ正則化されません。

### 4.2 実験での扱い

| 手法名 | 内容 |
|---|---|
| `gcca` | パッケージ v1.2.1 をそのまま呼ぶ($\lambda = 10^{-6}$) |
| `gcca_pos` | **同じ $C_{12}$、$D_{mm}$、同じ loading 正規化**で、$\rho > 0$ の上位 $k$ 個だけを選ぶ実験側の版。等価な白色化 SVD $D_{11}^{-1/2} C_{12} D_{22}^{-1/2} = P\,\mathrm{diag}(\rho)\,Q^\top$、$w_1 = D_{11}^{-1/2}p$、$w_2 = D_{22}^{-1/2}q$ で解く |
| `gcca_pos_l<λ>` | 同上で $\lambda \in \{0.01, 1, 100\}$ |

`gcca_pos` は別の CCA ではなく、パッケージの定式化から固有値の選択だけを変えたものです。パッケージの独立な方向と一致することを確認しています(T8、$|\cos| = 1.000000$)。$\lambda \to \infty$ では $D \to \lambda I$ となり、行中心化・非正規化の PLS に近づきます。$\lambda$ は評価ラベルで選ばず、全水準の結果を報告しています。

## 5. Paired PLS(参照)

既存 `src/run_pls_paired.R` と同じ計算です(列中心化、$X_1^{c\top} X_2^c$ の SVD、$Z_m = X_m^c W_m$)。対応のあるサンプルを使う参照で、メタデータは使いません。既存出力との一致を T10 で確認しています。

## 6. 評価指標

既存 `src/evaluate.R` と同じ定義です。評価には ground-truth ラベルだけを使い、手法に渡したメタデータは使いません。

- **ARI / NMI**:各モダリティのスコアを k-means(`centers` = 真のクラス数、`nstart = 20`、`iter.max = 100`)でクラスタリングし、真のラベルと比較。X1 と X2 の平均を `ARI_mean`、`NMI_mean` とする。NMI は $I(a;b)/\sqrt{H(a)H(b)}$。
- **kNN label-transfer accuracy**:$k = 5$、ユークリッド距離、多数決。`1to2` は X1 のスコアを参照に X2 の各サンプルのラベルを予測、`2to1` はその逆。両方向と平均を報告。
- **Macro-F1**:kNN 予測のクラスごとの F1 の単純平均(方向ごと、および平均)。
- **Per-class accuracy**:kNN 予測のクラスごとの recall。`balanced_acc_mean` はその単純平均。
- **成分ごとの情報量**:スコア各列の相関比 $\eta^2$(クラス間分散/全分散)と、クラス重心スコアのモダリティ間相関。
- **ランク指標**:数値ランク($\sigma_j > 10^{-8}\sigma_1$ の個数)、エントロピー有効ランク $\exp(-\sum p_j \log p_j)$、participation ratio $(\sum\sigma_j^2)^2/\sum\sigma_j^4$。

既存との違いは 1 点だけで、k-means の直前に `set.seed(seed)` を置きました(既存 `evaluate.R` は k-means の seed を固定していません)。

## 7. 実装ファイル

| ファイル | 内容 |
|---|---|
| `src/revision/methods.R` | 全手法(`fit_gpls`, `fit_gpls_core`, `fit_aggpca`, `fit_gcca_pkg`, `fit_gcca_pos`, `fit_pls_paired`) |
| `src/revision/common.R` | 評価指標、ランク指標、I/O |
| `src/revision/test_tiny.R` | 極小データでの検証(T1–T10)。通らないと本実験は走らない |
| `src/revision/simulate_revision.R` | 粒度・不均衡実験のデータ生成 |
| `src/revision/corrupt_metadata.R` | 既存データ+段階的な誤ラベル |
| `src/revision/run_methods.R` | 1 データセットで全メタデータ条件 × 全手法を実行 |
| `src/revision/evaluate_revision.R` | 評価 |
| `src/revision/bench_cost.R` | 計算コスト(1 手法 1 プロセス) |
| `src/revision/summarize_revision.R` | 平均、95% CI、対応のある差 |
| `src/revision/plot_revision.R` | Figure |
