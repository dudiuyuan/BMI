# BMI Project 11 · 组内整合包

用 DTW、Euclidean 或 Pearson 距离对基因表达时间序列做 K-medoids 聚类。

| 位置 | 内容 |
| --- | --- |
| algorithm/ | 距离计算、K-medoids 和调参 notebook。 |
| data/preprocessing.py | 运行时过滤缺失较多的基因、填补缺失并逐基因中心化。 |
| data/simulated/ | 模拟生成脚本、验证集和测试集。 |
| data/real/GSE3635/ | GEO 表达矩阵 expression.csv。 |
| data/real/Biological_validation/ | Spellman 和 GO 注释。 |
| benchmarks/ | 模拟 benchmark 代码，结果保存在其 results/ 子目录。 |
| biological_validation/ | 生物学验证代码，结果保存在其 results/ 子目录。 |
| algorithm/cluster_plots.py | 绘制已有聚类的表达轨迹，供模拟和真实数据共用。 |
| benchmarks/plotting.py | 绘制 benchmark 评分图。 |
| results/ | 主聚类命令的默认输出位置；simulated_data/ 和 real_data/ 是两份结果的汇总副本。 |
| kshape/ | 与 k-Shape（Paparrizos & Gravano 2015）在模拟 benchmark 上的横向对比。 |

## 安装环境

主聚类和模拟评分只使用 Python 标准库。完整环境包含验证、绘图和调参依赖，从项目根目录运行：

~~~bash
conda env create -f environment.yml
conda activate bmi-project11
~~~

已在 macOS Apple Silicon、Python 3.11.14 的隔离环境中核验依赖导入、150 基因聚类示例和 Numba DTW 编译。具体版本见 `environment.yml`。已有 Python 3.11.14 环境时，可用 `python3 -m pip install -r requirements-optional.txt` 只安装绘图与生物学验证依赖。调参 notebook 可在完整环境中运行 `jupyter lab` 打开。

## 聚类一份表达矩阵

从项目根目录运行，输入 CSV 的第一列为 gene_id，其余列为依时间排序的 t0、t10、t20 等。缺失值可以留空。

~~~bash
python3 run_experiments.py cluster --input 'data/simulated/test dataset/baseline/seed94000/expression.csv' --k 6 --seed 42 --output results/example
python3 run_experiments.py cluster --input data/real/GSE3635/expression.csv --method Time --k 6 --output results/GSE3635
~~~

`--input` 必须由用户指定，可替换为任意符合格式的表达矩阵。运行时在内存中预处理，默认使用 Time DTW（step_penalty=0、time_penalty=2），再用 K-medoids 分簇。`--method` 可选 `standard`、`Diagonal`、`Time`、`"Diagonal & Time"`、`euclidean` 或 `pearson`；`--k` 默认 6，`--seed` 默认 42。

`--output` 是输出父目录，默认使用项目根目录的 `results/`，可以省略。每次运行会在其中新建 `输入文件名_方法_k值_s种子_时间/`，终端打印实际结果路径。该目录只生成 `clusters.csv`，包含保留基因的 `gene_id`、`cluster` 和 `is_medoid`（1 表示该簇的代表基因）。可加 `--limit 120`，只对预处理后前 120 个基因试跑。

## 绘制已有聚类

使用同一份输入表达矩阵，将 `RUN_DIRECTORY` 替换为终端打印的 `clusters.csv` 所在目录名：

~~~bash
python3 run_experiments.py plot --input 'data/simulated/test dataset/baseline/seed94000/expression.csv' --run-dir 'results/example/RUN_DIRECTORY'
~~~

此命令按 `gene_id` 对齐表达数据和已有分簇，不计算距离或重新聚类。它在原运行目录中追加：

| 文件 | 内容 |
| --- | --- |
| cluster_profiles.csv | 每簇的编号、基因数、medoid 基因 ID 及其中心化表达轨迹。 |
| cluster_profiles.png | 每簇一个面板：灰线为成员曲线，红线为 medoid；各面板使用相同坐标尺度。 |

绘图需要 Matplotlib。测试代码可在完整环境中运行 `python3 -m unittest discover -s tests -v`，检查独立运行目录、标签与表达量的 ID 对齐，以及不同簇数下的绘图输出。

## 模拟数据和 benchmark

~~~bash
python3 -m data.simulated.generate_data --output benchmarks/results/generated_data
python3 run_experiments.py synthetic --groups baseline sweep --plots
~~~

模拟数据每个 seed 目录包含 expression.csv 和 ground_truth.csv。生成器输出的 tuning/ 对应验证集，benchmark/ 对应测试集。验证集有 5 份 baseline，测试集有 5 份 baseline 和 100 份 sweep。测试集 sweep/ 下的 sweep_index.csv 记录每个实验条件和数据路径。

benchmark 默认读取测试集。对每份表达矩阵预处理一次，然后分别跑六种距离方法。results.csv 记录每个数据 seed 的分数，baseline_summary.csv 和 sweep_summary.csv 按方法和扰动条件汇总。predictions/ 按数据分小文件夹：baseline/seed<种子>/<方法>/predictions.csv，sweep/<扰动>/level<档位>/seed<种子>/<方法>/predictions.csv；每行是一个基因的预测簇、真实标签、是否 medoid 和 silhouette，results.csv 的 prediction_file 列指向对应文件。加 --save-distances 会把每个距离矩阵另存到 distances/，文件较大，默认不保存。ARI 和 NMI 使用预处理后保留基因的 true_cluster 标签。--plots 用 Matplotlib 出图，也可以用 python3 -m benchmarks.plotting 单独读取 results.csv。

每次 benchmark 默认在 `benchmarks/results/` 下新建 `run_时间/`，也可用 `--output` 指定一个尚不存在的运行目录。当前完整 benchmark（5 份 baseline 和 100 份 sweep）的结果直接放在 `benchmarks/results/`。

## 与 k-Shape 对比

k-Shape 的官方实现不放进本仓库，第一次使用前在 kshape/ 里克隆：

~~~bash
cd kshape
git clone https://github.com/thedatumorg/kshape-python.git
python3 benchmark_kshape.py
~~~

kshape_method.py 原样调用 kshape-python 的 CPU 版本，只额外做逐基因 z-score、固定随机种子并取 5 次随机初始化中簇内 SBD 总和最小的一次。benchmark_kshape.py 复用本项目的预处理、数据读取和评分函数（同样的测试集、k=6、seed=42），结果写到 kshape/results/kshape_时间/，列名与 benchmarks/results/results.csv 一致。compare.ipynb 合并两份结果并画图。

## GSE3635 和生物学验证

expression.csv 整理自 GEO 的 Series Matrix，保留标准酵母 ORF、GSM81064–GSM81076 对应的 0–120 分钟数据，以及原来的表达值和缺失。输入有 6,215 个基因和 13 个时间点，运行预处理后保留 6,214 个基因。这里的表达值是 GEO 发布的标准化 log 表达比值。 [GEO GSE3635](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE3635) [Series Matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE3nnn/GSE3635/matrix/GSE3635_series_matrix.txt.gz)

~~~bash
python3 run_experiments.py biological
python3 -m biological_validation.plotting
~~~

biological_validation/validation.py 比较标准 DTW、欧氏、皮尔森和 best DTW（Time 模式），用同一套 K-medoids 分六簇。用种子 42 的分簇做 Spellman 和 GO 富集及 10,000 次置换检验，用种子 42–61 评估初始化稳定性。结果写成 5 张表（`summary.csv`、`pair_sharing.csv`、`enrichment.csv`、`clusters.csv`、`annotations.csv`），保存在 `biological_validation/results/`，每张表的含义见该目录的 README.md。biological_validation/plotting.py 读取这些表，把 5 张图保存到 `biological_validation/results/figures/`；加 `--svg` 会同时保存 svg。

置换检验在各注释场景的基因背景内打乱簇标签，保留簇大小，并对四种方法的检验结果做 BH 校正。距离矩阵、k-medoids 结果和置换检验都缓存在 `biological_validation/results/cache/`。距离矩阵（`.npy`）受 Git 忽略规则管理，只有缺少某个种子的聚类结果时才会重新计算。

可选依赖见 requirements-optional.txt。
