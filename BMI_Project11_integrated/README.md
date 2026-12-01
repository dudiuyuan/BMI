# BMI Project 11 · 组内整合包

用基因表达时间序列计算距离和 K-medoids 聚类。模拟数据用于测量已知类别的恢复情况，GSE3635 用于独立的生物学验证。

| 位置 | 内容 |
| --- | --- |
| algorithm/ | DTW、Euclidean、Pearson 和 K-medoids。 |
| benchmarks/ | benchmark.py 跑模拟实验，real_clustering.py 生成真实数据分簇，metrics.py 算分，biological_validation.py 验证分簇。 |
| plotting/ | medoid 与 k 敏感性图函数，以及模拟 sweep 的汇总图。 |
| data/simulated/ | simulation.py 和 generate_sweep.py，及配套的模拟矩阵、真值和 sweep。 |
| data/real/GSE3635/ | centered.csv 是真实数据聚类的输入矩阵。 |
| data/real/Biological_validation/ | Spellman 参考表。 |
| data/preprocessing.py | 模拟数据生成后做缺失过滤、插补和中心化。 |
| results/ | 运行产生的分簇、分数、耗时、核验记录和图。 |

代码目录中的空 __init__.py 用来声明普通 Python 包。

## 运行模拟 benchmark

用 Python 3.10+，在项目根目录运行：

~~~bash
python3 run_experiments.py synthetic
python3 run_experiments.py synthetic --generate --output results/synthetic_generated
python3 run_experiments.py synthetic --groups baseline sweep --plots --output results/synthetic_full
~~~

默认跑 12 个基因的 smoke 输入，写入 results/synthetic。--generate 先调用 data/simulated 中的生成器，把新表达矩阵和真值保存到该次输出目录的 generated_data/，preprocessing.py 会先清洗生成的表达矩阵，随后计算距离、K-medoids、ARI、NMI 和耗时。使用已有输入时可以传 --data-dir。完整 sweep 有五种扰动、四档强度和五个数据种子。每个条件同时报告六类相位标签和五类形状标签。

预处理写出聚类读取的 centered.csv 和两份缺失处理日志。连续缺失上限默认关闭，沿用原来的 40% 总缺失比例阈值。要测试连续缺失的影响，可以加 --max-gap 2，允许最多 2 个连续缺失点，超过就过滤该基因。过滤前逐基因的最长缺失长度记在 row_log.csv，新规则额外过滤的基因数记在 preprocessing_log.json。比较相同种子的结果时，和 ARI/NMI 一起报告基因保留率。

~~~bash
python3 run_experiments.py synthetic --generate --groups challenge --max-gap 2 --output results/challenge_gap2
~~~

results.csv 每行记录一个输入、距离方法和评分任务。predictions/ 保存按 gene_id 联接的标签和 medoid 标记。--plots 产生完整 sweep 的汇总表和图，需要 Pillow。plotting/cluster_plots.py 的代表轨迹和 k 敏感性函数需要 Matplotlib。

更改数据、种子、算法版本或生成方式时，请选用新的 --output 目录。读取缓存的行会保留原始计算耗时，并在表里标明缓存复用。

## 真实数据聚类和生物学验证

~~~bash
python3 run_experiments.py real --method euclidean
python3 run_experiments.py biological
~~~

随包的 centered.csv 来自 [GEO GSE3635 发布的 Series Matrix](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3635)。数据准备时保留标准酵母 ORF，过滤缺失超过 40% 的基因，按时间做线性插补并逐基因减均值。矩阵包含 6,214 个基因和 13 个采样时间点。

1. real 读取 centered.csv，计算选定的距离并跑 K-medoids，默认 k=5。输出写到 results/real_clustering/<method>/，含 assignments.csv、medoids.csv 和 run.json。要比较更多方法，分别用 --method pearson、--method standard 或其他 DTW 模式运行。完整 DTW 的两两距离计算需要较长时间。--limit 120 可先试跑，默认输出到 results/real_smoke/。
2. biological 默认在 results/real_clustering/ 查找各方法的 assignments.csv，再与 data/real/Biological_validation/ 下的 Spellman 参考对齐。可用 --assignments-dir 改用另一份分簇输出，也可重复用 --assignment METHOD=CSV 指定分簇表。输出写到 results/biological/。加 --enrichment 可用 SciPy 做 Process 富集检验。

程序使用各方法共有的基因，再按 ORF 与 Spellman 匹配。Process 和 Function 分别排除缺失注释。Functional coherence 是同簇且有注释的基因对中，具有相同标签的比例。Function 以清理空格和大小写后的文本做精确匹配。置换检验固定簇及簇大小，默认打乱 1,000 次注释，报告观察值、置换均值、单侧 p 值和 BH 校正值。

results/reference/real_clustering/ 保留上一版从原 BMI 仓库归档的七份分簇。若要复查参考结果，可以运行：

~~~bash
python3 run_experiments.py biological --assignments-dir results/reference/real_clustering --output results/biological_reference_check
~~~

## 单独运行算法和生成器

~~~bash
python3 -m algorithm.dtw --mode standard --input data/simulated/smoke/processed/centered.csv --output results/dtw_example
python3 -m data.simulated.generate_sweep --output results/generated_sweep
~~~

可选依赖见 requirements-optional.txt。完整模拟 benchmark 用 Python 3.12.14 和 Pillow 13.0.0 生成图表。Process 富集用 SciPy 1.13.1 验证。此包用于组内对接，最终提交时请按 ICA guidance 核对 AI 使用范围和软件文档。
