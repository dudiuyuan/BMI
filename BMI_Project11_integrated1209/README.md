# BMI Project 11：基因表达时间序列聚类

主程序用 DTW 和 K-medoids 对表达矩阵聚类，默认使用调好的 Time DTW。模拟 benchmark 对照 Euclidean、Pearson 和 k-Shape。GSE3635 的生物学验证使用 Spellman 和 GO 注释。

## 目录

- main.py 是聚类一份表达矩阵的入口。
- src/input/ 包含 CSV 读写、表达矩阵预处理和模拟数据生成脚本。
- src/main_method/ 包含 DTW、K-medoids 和聚类轨迹图。parameters/ 保存调参 notebook。
- src/benchmark/ 跑模拟对照实验和算分。
- src/biological_validation/ 计算真实数据的统计表并出图。
- data/ 存放真实数据、模拟表达矩阵、真实标签和扰动索引。
- results/ 存放正式 benchmark 和 biological_validation 结果。

## 安装

已用 Python 3.9.6 验证 CPU 实现。安装时需要 Git 来拉取固定版本的 kshape-python。从项目根目录运行：

~~~bash
python3 -m pip install -r requirements.txt
~~~

DTW 的动态规划和 K-medoids 由本项目实现。k-Shape 基线直接调用 The Datum Lab 的 [kshape-python CPU 实现](https://github.com/thedatumorg/kshape-python/commit/778e735624d15848556e4d23fe38c321d453937a)，MIT 许可。论文见文末的 k-Shape 参考文献。

## 单份矩阵

输入是 CSV，第一列为 gene_id，后续列按时间排列，如 t0、t10、t20。缺失项可以留空。

~~~bash
python3 main.py --input 'data/simulated_data/test dataset/baseline/seed94000/expression.csv' --mode Time --k 6 --seed 42 --output /tmp/bmi-cluster-example
~~~

程序先预处理，再按 --mode 计算两两距离，最后运行 K-medoids。--mode 可选 standard、Diagonal、Time 和 "Diagonal & Time"，默认 Time。--k 默认 6，--seed 默认 42，用于 K-medoids 初始化。输出目录包含：

- clusters.csv 保存保留基因的簇编号和代表基因标记。
- cluster_profiles.csv 保存每个簇的代表基因及中心化表达曲线。
- cluster_profiles.png 展示每簇的成员曲线和代表曲线。

## 模拟 benchmark

两套实验直接运行，固定 K=6 和聚类 seed=42，读取 data/simulated_data/test dataset 中的 baseline 和全部 sweep 档位。每个实验条件的分数先在每份数据上计算，再对该条件的五份模拟数据取平均。真实标签用 gene_id 与预处理后保留的基因对齐。

### 扰动对比

~~~bash
python3 -m src.benchmark.run_benchmark
~~~

每个数据条件都比较以下七种方法。四种 DTW 的参数由 src/main_method/dtw.py 中的 MODES 定义。

| 方法 | CSV 中的名称 | 实验角色 |
| --- | --- | --- |
| Euclidean + K-medoids | euclidean | 简单对照，比较同一时间点的表达差异 |
| Pearson + K-medoids | pearson | 简单对照，比较轨迹的相关性 |
| Standard DTW + K-medoids | dtw_standard | 常规 DTW 对照，两个罚项均为零 |
| k-Shape | kshape | 已发表的时间序列聚类对照 |
| Step-only DTW + K-medoids | dtw_step | 消融实验，观察步长罚项的效果 |
| Combined DTW + K-medoids | dtw_step_time | 消融实验，观察组合配置的效果 |
| Time-only DTW + K-medoids | dtw_time | 验证集选出的主方法 |

输出位置是 results/benchmark/benchmark_perturbation/，baseline 和 sweep 分开放。各条件的 metrics.csv 一行对应一种方法，记录 ARI、NMI、silhouette、耗时的均值。Silhouette 使用该方法的距离。k-Shape 的配对 SBD 只用于算分，耗时列记录预处理中的标准化和五次拟合及选优。为减少每轮启动进程的开销，benchmark 用单线程工作池处理 k-Shape 内部的距离计算。

k-Shape 对每条轨迹做 z-score，每份数据固定用五个连续的聚类 seed，保留到各自簇中心的形状距离总和最小的结果。传入的簇数是 6，ARI 和 NMI 使用得到的标签直接与真实标签比较。Silhouette 只在预测有至少两个簇且簇数小于基因数时有定义，均值使用有定义的结果，全部无定义时留空。

### DTW 参数敏感性

~~~bash
python3 -m src.benchmark.run_sensitivity
~~~

用验证集调参 notebook 中相同的 penalty 网格，在测试集的 baseline 和全部 sweep 档位上观察结果。代码中的默认参数沿用验证集选定的配置。

输出位置是 results/benchmark/benchmark_sensitivity/。各条件的 parameter_metrics.csv 只含 step_penalty、time_penalty、ari_mean、nmi_mean。ari_heatmap.png 画平均 ARI，色标统一，图中标出当前默认配置和该条件下观察到的最高分配置。

每个 seed 的表达矩阵和 ground_truth.csv 在运行时统一预处理。调参 notebook 使用 data/simulated_data/validation dataset。

## 生成验证集和测试集

从项目根目录运行一条命令即可生成两套正式模拟数据。

~~~bash
python3 -m src.input.generate_data
~~~

- 验证集写入 `data/simulated_data/validation dataset/`，使用 seed 63000–63004，每个 seed 生成一份 baseline。
- 测试集写入 `data/simulated_data/test dataset/`，使用 seed 94000–94004，每个 seed 生成一份 baseline 和 20 份扰动数据。

如需在其他目录复现这两套数据，可以在 Python 中调用 `build(output)`。

## 生物学验证

~~~bash
python3 -m src.biological_validation.validation
python3 -m src.biological_validation.plotting
~~~

GSE3635 表达矩阵来自 [GEO Series Matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE3nnn/GSE3635/matrix/GSE3635_series_matrix.txt.gz)，保留标准酵母 ORF 及 0 至 120 分钟的 13 个采样点。运行预处理后有 6,214 个基因。生物学验证使用六簇，比较标准 DTW、Time DTW、Euclidean 和 Pearson，并基于 Spellman / GO 注释生成表格和图。已有缓存与当前数据和参数吻合时可直接重算统计表和图。

## k-Shape 参考文献

- 软件实现。The Datum Lab. *kshape-python*，MIT 许可，固定版本 778e735624d15848556e4d23fe38c321d453937a。[GitHub 源码](https://github.com/thedatumorg/kshape-python/tree/778e735624d15848556e4d23fe38c321d453937a)
- Paparrizos, J., and Gravano, L. (2015). *k-Shape: Efficient and Accurate Clustering of Time Series*. ACM SIGMOD, pp. 1855–1870. [DOI](https://doi.org/10.1145/2723372.2737793)
- Paparrizos, J., and Gravano, L. (2017). *Fast and Accurate Time-Series Clustering*. ACM Transactions on Database Systems, 42(2), Article 8. [DOI](https://doi.org/10.1145/3044711)
