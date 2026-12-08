# biological_validation/results 说明

这里是 `python3 run_experiments.py biological`（计算表格）和 `python3 -m biological_validation.plotting`（画图，加 `--svg` 同时存 svg）的输出。

## 这次分析做了什么

- 数据：GSE3635（酵母 α-factor 同步的细胞周期，0–120 分钟，每 10 分钟一次），预处理后 6,214 个基因。
- 聚类：四种距离（standard DTW、Euclidean、Pearson、best DTW = Time 模式），都用组里的 k-medoids，k = 6，对全部 6,214 个基因聚类。
- 种子：42–61 共 20 个。富集检验、置换检验和 `clusters.csv` 只用种子 42；20 个种子用来看结果稳不稳。
- 参照注释只覆盖 Spellman 1998 的 800 个周期基因（数据里有 793 个），共四种：

| 注释 | 含义 | 背景基因数 |
| --- | --- | --- |
| Phase | Spellman 给的峰值时期（G1、S、S/G2、G2/M、M/G1） | 793 |
| Process_fine | Spellman 表里的原始 Process 条目（共 134 个） | 398 |
| Process_coarse | Process 条目用 14 条正则规则归成的大类 | 367 |
| GO_BP / GO_all | `GO_long.csv` 的直接 GO 注释；GO_BP 只取生物学过程，GO_all 包括三个方面 | 665 / 740 |
| common_*（只用于共享比例） | 同时有 Process_coarse 和 GO_BP 注释的基因，让两种注释在同一批基因上比较 | 362 |

所有检验都只在"有该种注释的基因"里做，所以背景基因数不同。

## 建议先看

1. `summary.csv`：同簇基因是否更常共享注释，一页就是全部结论。
2. `figures/seed_stability.png`：上表的柱状图。
3. `figures/GO_BP_enrichment.png`：每种方法的每个簇富集到了哪些 GO 生物学过程。

## 表格

### summary.csv —— 同簇共享注释比例（每种注释 × 每种方法一行）

| 列 | 含义 |
| --- | --- |
| `annotation`, `method`, `n_genes` | 注释、方法、背景基因数 |
| `ratio_mean`, `ratio_sd`, `ratio_min`, `ratio_max`, `n_seeds` | 20 个种子上"共享比例 / 随机期望"的统计；大于 1 说明同簇基因比随机配对更常共享注释 |
| `seed42_share` | 种子 42：同簇基因对中至少共享一个注释的比例 |
| `expected_share` | 任意两个背景基因共享注释的比例，即随机分组时的期望 |
| `seed42_ratio` | `seed42_share / expected_share` |
| `permutation_null_mean`, `permutation_p`, `permutation_z` | 保持簇大小、打乱簇标签 10,000 次的置换检验（种子 42）；p 最小为 1/10001 ≈ 0.0001 |
| `permutation_q` | 24 个检验（6 种注释 × 4 种方法）一起做 BH 校正 |
| `k`, `permutations`, `GO_release`, `step_penalty`, `time_penalty` | 运行参数；DTW 参数只对两种 DTW 方法有值 |

### pair_sharing.csv —— 共享比例的明细

每行是一个"注释 × 方法 × 种子 × 簇"。`cluster = all` 的行是整个分簇（20 个种子都有），`cluster = 0–5` 的行是种子 42 的单个簇。列：`n_genes`、`n_pairs`（同簇基因对数）、`shared_pairs`（其中共享注释的对数）、`share`、`expected_share`、`ratio`。

### enrichment.csv —— 每簇 × 每个注释标签的富集检验（种子 42）

| 列 | 含义 |
| --- | --- |
| `annotation` | Phase、Process_fine、Process_coarse、GO_all，或 `Spellman_cycle_genome`（见下） |
| `method`, `cluster`, `term`, `term_name`, `GO_aspect` | 方法、簇、注释标签 |
| `N`, `K`, `n`, `a`, `b`, `c`, `d` | 2×2 表：背景基因数、带该标签的基因数、簇内基因数、簇内带标签的基因数，其余三格 |
| `fold` | (a/n) / (K/N)，富集倍数 |
| `p_enrichment`, `q_enrichment` | 单侧超几何检验（是否富集）及 BH 校正（同一 annotation 内一起校正） |
| `phi`, `p_phi`, `q_phi` | φ 相关系数、双侧 Fisher 检验及 BH 校正（同时看富集和缺失） |
| `significant_enrichment` | q_enrichment < 0.05、a ≥ 3 且 fold > 1 |
| `hit_genes`, `Functions` | 命中的基因，以及它们在 Spellman 表里的功能描述 |

只测在背景里至少有 5 个基因的标签。`annotation = Spellman_cycle_genome` 的 24 行把背景换成全部 6,214 个基因，检验 793 个周期基因是否富集在某个簇里。

常用筛法：

- 只看显著结果：`significant_enrichment = True`
- 每簇最显著的功能：`annotation = GO_all`、`GO_aspect = biological_process`、`significant_enrichment = True`，按 `method`、`cluster` 分组后按 `q_enrichment` 排序
- 某个簇的全部检验：按 `annotation`、`method`、`cluster` 筛选

### clusters.csv —— 种子 42 的分簇

每个基因一行：`gene_id`、`spellman_phase`（非周期基因为空），以及每种方法的 `<方法>_cluster` 和 `<方法>_is_medoid`（1 表示该簇的代表基因）。

### annotations.csv —— 用到的全部注释

每行是一个"基因 × 注释标签"：`source`（Spellman_phase、Spellman_process 或 GO）、`term`、`term_name`、`category`（Process 条目被正则归到的大类，空表示没归进任何类）、`GO_aspect`、`putative`、`in_expression`（基因是否在 GSE3635 里）。common_* 用的 362 个基因 = 在表达数据里、有非空 `category` 的 Spellman_process 行的基因，与有 biological_process 的 GO 行的基因的交集。

## 图

| 文件 | 内容 |
| --- | --- |
| `figures/seed_stability.png` | 四种注释下共享比例 / 随机期望，20 个种子的均值 ± 标准差，虚线 = 随机 |
| `figures/GO_BP_enrichment.png` | 每种方法一行，每簇最显著的 3 个 GO 生物学过程；点大小 = 命中基因数，颜色 = −log10 q，黑边 = 显著 |
| `figures/Phase_phi_balloon.png` | 簇 × 时期的 φ 系数，时期按细胞周期顺序排列；红 = 富集，蓝 = 缺失，星号 = q_phi < 0.05 |
| `figures/Process_coarse_phi_balloon.png` | 同上，换成 14 个 Process 大类 |
| `figures/cluster_profiles.png` | 每种方法一行、每簇一格的表达轨迹，灰线 = 成员，红线 = medoid |

## 缓存（cache/）

| 位置 | 内容 |
| --- | --- |
| `cache/seed_runs/k6/<方法>/seed_<N>.npz` | 每个种子的 k-medoids 结果（labels、medoids、objective、seconds） |
| `cache/permutations/<注释>/` | 置换检验结果，文件名里的 hash 对应具体的注释和分簇 |
| `cache/distances/<方法>/distance_matrix.npy` | 距离矩阵，不进 git；只有缺少种子结果时才会计算，DTW 两种比较慢 |

缓存都在时，整个 `biological` 几秒就能跑完。换了 k 会写到新的 `seed_runs/k<k>/`，不会读到旧结果。
