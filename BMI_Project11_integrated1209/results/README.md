# 运行结果

- benchmark/benchmark_perturbation/ 按 baseline 和 sweep 保存固定配置下的七种方法平均评分。
- benchmark/benchmark_sensitivity/ 按 baseline 和 sweep 保存每组 penalty 的平均 ARI、NMI 及 ARI 热图。
- biological_validation/ 保存 GSE3635 生物学验证的统计表、图和缓存。

每个模拟条件用同一组五份数据。扰动及敏感性分析都固定 K=6，默认 DTW 参数沿用验证集调参结果。
