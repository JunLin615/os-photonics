# Beam weighting and heat / 光束加权与点热源

```python
from os_photonics import solve
case = dict(task="beam", source="synthetic",
            stack=dict(substrate_n=1, layers=[dict(n=[1,2], thickness_nm=1e6)]),
            rays=[dict(band="pump", wavelength_nm=532, polarization="s",
                       angle_deg=0, point_m=[x,0,0], power_W=p)
                  for x,p in [(0,0.5),(0.001,1.5)]])
heat = solve(case)["result"]["heat"]
```

Each ray is an incoherent quadrature sample with integrated incident watts and a supplied surface hit in the right-handed bench frame (metres). The opaque limit gives R=1/2, T=0 and reproduces [this exchange fixture](../examples/heat.json). The centroid is 0.75 mm along x. The output carries the input source label. Keep the full request for provenance. Report target projection distances and uncovered watts separately. The model collapses all layer depths and ignores lateral walkoff, substrate heating, scattering, luminescence and thermal conversion delays. Only use the heat export if all film losses thermalize locally. Tiny negative computed absorption down to −1e−12 is rounded to zero in heat only.

Replace stack with spectrum containing kind (synthetic, measured or fitted), source and rows of wavelength_nm, angle_deg, polarization, R, T. Exact matches only. Missing conditions contribute uncovered_W and bound the possible transmitted fraction between zero and full transmission for that portion. Phase and absorption stay unknown. Bounds exclude instrument and quadrature errors.

每个采样点给定入射瓦数与右手 bench 坐标系下的膜面位置（米）。波段按 band 分组，互不相干。膜层吸收全部就地转热时，才能将 heat 交给热学模型。模型忽略层深、横向偏移和基底发热。接收方需另报映射距离和遗漏功率。合成算例用厚吸收层的解析极限核对总功率、各点功率与质心。外部功率谱只做条件完全匹配，缺失部分用透射上下界表示，不推断相位或吸收。

## Uncertainty of reported power / 功率不确定度

For imported spectra the uncertainty field in each band treats R and T separately. sigma_R and sigma_T are absolute power-fraction standard uncertainties. A reused row contributes its total incident watts times its sigma, so splitting a ray never reduces its uncertainty. Missing channels (missing_W) and recorded fractions without uncertainties (no_sigma_W) prevent a total sigma_W from being reported. independent_rows_W assumes independent rows and arbitrary_correlation_upper_W sums their absolute weighted sigmas.

The default sigma_W uses independent distinct rows. For a known correlation model, supply signed components after import. For example, add `"shared_T":{"zero":0.03}` to a row with sigma_T=0.05. This assigns 0.03 to a common unit-variance factor named zero and leaves 0.04 independent. Matching names share a factor across rows. Different factors and residuals are independent. Opposite signs can cancel. Two watts on this row and one watt on a second row with sigma_T=0.06 entirely assigned to the same positive factor give sqrt(0.08²+0.12²) W combined standard uncertainty. The value is neither a confidence interval nor a model of joint R,T or inter-band covariance. Source powers are assumed exact.

同一条光谱记录重复使用时先合并入射功率，不会因光线拆分而降低不确定度。不同记录默认独立，可在导入后按 shared_R、shared_T 声明有符号的共同误差分量。同名因子共同变化，其余独立部分按方差相减计算。数据缺失时不估算总标准不确定度。输出单位为瓦，未处理入射功率误差、反射与透射之间或不同波段之间的协方差。

## Polarization bounds from incomplete data / 不完整光谱的偏振约束

```json
{"task":"beam","source":"synthetic beam","spectrum":{"kind":"synthetic","source":"synthetic vendor","passive_bounds":true,"rows":[{"wavelength_nm":532,"angle_deg":45,"polarization":"unpolarized","T":0.1,"abs_error_T":0.01}]},"rays":[{"polarization":"s","angle_deg":45,"wavelength_nm":532,"band":"pump","power_W":3},{"polarization":"p","angle_deg":45,"wavelength_nm":532,"band":"pump","power_W":1}]}
```

Opt in with spectrum.passive_bounds=true on an imported spectrum.
Supply explicit absolute half widths abs_error_T and/or abs_error_R
for every reported coefficient. Zero asserts exact data. Standard
uncertainties and shared components do not define these limits.
Each unpolarized row specifies the equal-weight mean of local s and p.
Use only mutually incoherent s,p powers for the same specimen, incidence
plane, wavelength and detection geometry. All recorded constraints at
identical wavelength and angle must hold together. No interpolation.

For target X (T or R) require individual bounds and bounds on Xs+Xp.
Eliminate the complementary Y (R or T) using passivity in each channel.
Its required lower sum must fit below
min(Ys_max,1−Xs)+min(Yp_max,1−Xp). Expanding both minima leaves
individual and sum constraints on X. Combine all incident s,p powers
at the same condition within a band before optimizing. To minimize,
choose the smallest feasible sum then allocate as little as possible
to the heavier channel. Reverse both choices for the maximum.

返回的 reflected_W 和 transmitted_W 均为区间。不同量和波段的极值
未必可同时达到。uncovered_W 仅统计没有任何对应记录的功率；
只有平均值的条件即使已覆盖，仍可能存在较大的偏振不确定性。
示例中 3 W 的 s 和 1 W 的 p 对应 0.18–0.66 W 透射。
等功率入射时透射率为 0.09–0.11。不能据缺失功率推断相位或热源。

For [bounded CSV input](spectra.md), `unaccounted_W` bounds the joint
remainder 1−R−T. First tighten individual and sum limits for each
polarization polygon. The polygon for collected R+T is their Minkowski
sum. Its edge normals come from the same individual and sum directions,
so add tightened support limits in each direction, then clip at unity
per polarization. Optimize collected power before subtracting from
incident watts. No attribution to heat or scattering is possible.
