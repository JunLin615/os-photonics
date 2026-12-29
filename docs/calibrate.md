# Candidate comparison / 候选膜系比较

Call solve with task `calibrate` and the request in [this executable example](../tests/calibrate.cjs). Each candidate uses the film stack format. Optional per-layer process limits filter declared material labels and thicknesses. The caller supplies optical constants consistent with those labels.

Supply observations with unique ids, a source, specimen, instrument, measured or synthetic kind, power fraction R or T as quantity, value, positive standard uncertainty sigma and split (fit or holdout). Each row has its own incoherent instrument kernel of wavelength_nm, angle_deg, polarization and positive weight samples. Weights are normalized per row. Only combine observations compatible with the modeled stack. Systematic error correction is external. For differing stacks see the specimen mapping below.

The result ranks candidates by sum of squared standardized residuals on fit rows. It retains all candidates within the caller's delta_chi2 of the minimum. Holdout scores never decide membership. The caller must enforce statistical independence across the split. Probe predictions and layer thickness ranges describe this finite set only. No statistical confidence level is implied. Compare the span with actual instrument uncertainty before scheduling a discriminating observation.

在 [测试样例](../tests/calibrate.cjs) 中，空气中的折射率 2 单层膜在 600 nm 下有两种可行厚度（150 和 300 nm）。400 nm 下反射率分别为 0.36 和 0。合成留出观测只用于校验，不影响筛选。按实际仪器的波长、角度、偏振分布加权，避免把理想单色结果当作测量。工艺约束按层声明材料名称、最小及最大厚度。输入者需核对材料名称与光学常数，并区分见证片、成品及测量来源。候选范围不代表统计置信区间。

## Correlated residuals / 相关残差

```python
from os_photonics.spectra import observations
# table from the CSV example in spectra.md
rows = observations(table, split="fit", quantity="T")
correlations = {"fit": {"order": [r["id"] for r in rows],
                        "matrix": [[1, 0.5], [0.5, 1]]}}
```

Pass rows as observations and correlations alongside candidates and delta_chi2. An unpolarized observation averages the s and p predictions equally. It does not create two independent observations. Assign a whole file to one split. The digest, line and quantity identify repeated observations. Renamed or reformatted copies, shared calibrations and repeated runs still require an independence review. Replace point kernels with the actual instrument weights if available.

By default row errors are independent. To include correlations, specify separate fit and holdout matrices with all ids for the respective split. Supply correlations of standardized errors, not dimensional covariance. A Cholesky solve gives the squared norm of whitened residuals. The solver rejects inconsistent ids, asymmetric inputs and non-positive or numerically unresolved pivots. The example coefficient 0.5 is synthetic.

CSV 转换器按完整文件指定拟合或留出，未偏振记录对应 s、p 预测值等权平均。按原文件摘要、行号和物理量识别重复观测。分别提供组内标准化误差的相关矩阵，默认独立。共同标定误差、文件改写及跨组重复仍需单独核查。示例相关系数为合成值。

## Witness to product / 从见证片到成品

```python
from os_photonics import solve
def sample(specimen, split, w, value):
    return dict(id=specimen, specimen=specimen, source="Airy", kind="synthetic",
                instrument="ideal", quantity="R", sigma=0.01, value=value, split=split,
                samples=[dict(weight=1, wavelength_nm=w, angle_deg=0, polarization="s")])
request = dict(task="calibrate", delta_chi2=1,
    candidates=[dict(substrate_n=1, layers=[dict(n=2, thickness_nm=d)]) for d in [150,300]],
    specimens=[dict(id="witness", source="synthetic", substrate_n=1.5,
                    layers=[dict(index=0, scale=0.5)]),
               dict(id="part", source="synthetic", substrate_n=1,
                    layers=[dict(index=0, scale=1)])],
    observations=[sample("witness", "fit", 600, 25/121),
                  sample("part", "holdout", 400, 0.36)])
result = solve(request)["result"]
assert result["retained"] == [0]
assert result["scores"][0]["holdout_chi2"] < 1e-10
```

With specimens supplied, every observation and probe must identify a mapped
specimen. Each mapping sets its own substrate and incident index (default 1
on the incident side), and selects candidate layers in increasing zero-based
order from incident side to substrate. An empty list models a bare substrate.
Multiply each candidate thickness by its positive scale, keeping the same
optical constants. Process limits and reported thickness ranges still refer
to the original candidate. The source should explain each transfer factor.
Repeat with alternative mappings to assess rate uncertainty. Only calibrate
accepts this option. Without mappings all rows use the same candidate stack.

指定 specimens 后，观测和探针均须注明样品。每个样品独立设置基底和
入射介质（入射侧默认 1），按从入射侧至基底的顺序选取候选层，序号
从零开始且严格递增。空列表表示裸基底。各层膜厚乘以正比例系数，
沿用候选材料光学常数。工艺限制与输出膜厚范围仍针对原始候选。
请保留比例系数来源，并改变映射复核沉积速率不确定度。此选项仅用于
calibrate。省略映射时，全部样品共用同一候选膜系。

At half rate the 150 nm candidate gives a 75 nm quarter wave at 600 nm
on the witness, with R = ((4−1.5)/(4+1.5))². The 300 nm alternative gives
a half wave with R = 0.04. The full-rate product is checked separately.
见证片按半速沉积，两个候选分别得到四分之一波与半波厚度。全速成品
的 400 nm 留出反射率只用于检验。以上均为合成条件。
