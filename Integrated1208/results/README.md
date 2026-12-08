# 主程序输出

本目录用于用户运行主聚类命令时的输出。省略 --output 时，程序默认在这里按输入文件名、方法、k、seed 和时间建立运行目录。

每个运行目录最初只有 clusters.csv。可选 plot 命令在同一目录导出 cluster_profiles.csv 和 cluster_profiles.png。

example/ 保留 documentation 中的 Time 方法示例：模拟测试集 baseline 的数据种子 94000，150 个基因，k=6，聚类种子 42。

模拟 benchmark 的结果保存在项目的 benchmarks/results/；生物学验证结果保存在 biological_validation/results/。具体位置见项目 README.md。
