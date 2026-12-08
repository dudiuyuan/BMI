# 主程序输出

本目录用于用户运行主聚类命令时的输出。省略 --output 时，程序默认在这里按输入文件名、方法、k、seed 和时间建立运行目录。

每个运行目录最初只有 clusters.csv。可选 plot 命令在同一目录导出 cluster_profiles.csv 和 cluster_profiles.png。

## 结果汇总

为方便查看，这里另存了两份已完成分析的结果副本：

| 目录 | 来源 |
| --- | --- |
| simulated_data/ | 模拟 benchmark，复制自 benchmarks/results/ |
| real_data/ | GSE3635 生物学验证，复制自 biological_validation/results/ |

程序只会写到 benchmarks/results/ 和 biological_validation/results/，不会自动更新这里的副本；重新运行后需要手动再复制一次。
