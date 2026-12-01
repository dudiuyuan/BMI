# 实验输出

- synthetic/：模拟分簇、评分、耗时和可选汇总图。
- real_clustering/<method>/：从 GSE3635 中心化矩阵重新计算的 assignments.csv、medoids.csv 和参数。
- real_smoke/<method>/：使用 --limit 时的试跑输出。
- biological/：四种距离的生物学验证结果，包括 tables/、figures/、seed_runs/ 和 permutations/。
- reference/：上一版模拟 sweep 汇总、七种历史 GSE3635 分簇和基于它们的生物学验证结果。

模拟和真实数据聚类命令支持 --output。生物学验证和独立绘图统一写入 biological/。
