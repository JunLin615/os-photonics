# Candidate comparison / 候选膜系比较

Call solve with task `calibrate` and the request in [this executable example](../tests/calibrate.cjs). Each candidate uses the film stack format. Optional per-layer process limits filter declared material labels and thicknesses. The caller supplies optical constants consistent with those labels.

Supply independent observations with unique ids, a source, specimen, instrument, measured or synthetic kind, power fraction R or T as quantity, value, positive standard uncertainty sigma and split (fit or holdout). Each row has its own incoherent instrument kernel of wavelength_nm, angle_deg, polarization and positive weight samples. Weights are normalized per row. Only combine observations compatible with the modeled stack. Corrections for systematic error, different specimen stacks and covariance are external.

The result ranks candidates by sum of squared standardized residuals on fit rows. It retains all candidates within the caller's delta_chi2 of the minimum. Holdout scores never decide membership. The caller must enforce statistical independence across the split. Probe predictions and layer thickness ranges describe this finite set only. No statistical confidence level is implied. Compare the span with actual instrument uncertainty before scheduling a discriminating observation.

在 [测试样例](../tests/calibrate.cjs) 中，空气中的折射率 2 单层膜在 600 nm 下有两种可行厚度（150 和 300 nm）。400 nm 下反射率分别为 0.36 和 0。合成留出观测只用于校验，不影响筛选。按实际仪器的波长、角度、偏振分布加权，避免把理想单色结果当作测量。工艺约束按层声明材料名称、最小及最大厚度。输入者需核对材料名称与光学常数，并区分见证片、成品及测量来源。候选范围不代表统计置信区间，未处理误差相关性。
