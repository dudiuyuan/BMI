# BMI Project 11 · 组内整合包

用基因表达时间序列计算距离和 K-medoids 聚类。模拟数据用于测量已知类别的恢复情况，GSE3635 用于独立的生物学验证。

| 位置 | 内容 |
| --- | --- |
| algorithm/ | DTW、Euclidean、Pearson 和 K-medoids。 |
| benchmarks/ | benchmark.py 跑模拟实验，real_clustering.py 生成真实数据分簇，metrics.py 算分，validation.py 验证分簇。 |
| plotting/ | medoid 与 k 敏感性图、模拟 sweep 汇总图，以及 biological_validation.py 生成的验证图。 |
| data/simulated/ | simulation.py 和 generate_sweep.py，及配套的模拟矩阵、真值和 sweep。 |
| data/real/GSE3635/ | centered.csv 是真实数据聚类的输入矩阵。 |
| data/real/Biological_validation/ | 真实数据验证用的 Spellman 和 GO 注释。 |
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
python3 -m plotting.biological_validation
~~~

随包的 centered.csv 来自 [GEO GSE3635 发布的 Series Matrix](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3635)。数据准备时保留标准酵母 ORF，过滤缺失超过 40% 的基因，按时间做线性插补并逐基因减均值。矩阵包含 6,214 个基因和 13 个采样时间点。

1. real 读取 centered.csv，计算选定的距离并跑 K-medoids，默认 k=5。输出写到 results/real_clustering/<method>/，含 assignments.csv、medoids.csv 和 run.json。要比较更多方法，分别用 --method pearson、--method standard 或其他 DTW 模式运行。完整 DTW 的两两距离计算需要较长时间。--limit 120 可先试跑，默认输出到 results/real_smoke/。
2. biological 比较标准 DTW、欧氏、皮尔森和 `best DTW`。`best DTW` 使用六类模拟调参中平均 ARI 最高的参数 `step_penalty=0`、`time_penalty=2`（平均 ARI 为 0.8941），在表中记作 `best-dtw`。命令从 GSE3635 生成缺失的距离矩阵，再用同一套 K-medoids 分六簇。用种子 42 的分簇做 Spellman 和 GO 富集及 10,000 次置换检验，用种子 42–61 评估初始化稳定性。统计表、缓存和运行参数写入 `results/biological/`，运行参数文件为 `results/biological/run.csv`。
3. plotting.biological_validation 从 `results/biological/run.csv` 和 `results/biological/tables/` 读取结果，并将图写入 `results/biological/figures/`。可以单独重画。

置换检验在各注释场景的基因背景内打乱簇标签，保留簇大小，并对四种方法的检验结果做 BH 校正。results/reference/ 保留历史分簇和旧版验证结果。生物学验证的距离矩阵保存在 `results/biological/distances/`。`.npy` 矩阵受 Git 忽略规则管理，首次运行会生成缺失的矩阵。

## 单独运行算法和生成器

~~~bash
python3 -m algorithm.dtw --mode standard --input data/simulated/smoke/processed/centered.csv --output results/dtw_example
python3 -m data.simulated.generate_sweep --output results/generated_sweep
~~~

可选依赖见 requirements-optional.txt。完整模拟 benchmark 用 Python 3.12.14 和 Pillow 13.0.0 生成图表。生物学验证使用 NumPy、SciPy 和 Numba，单独绘图使用 Matplotlib。此包用于组内对接，最终提交时请按 ICA guidance 核对 AI 使用范围和软件文档。
