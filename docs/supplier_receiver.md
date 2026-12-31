# From power spectra to receiver bounds / 功率谱到接收机界限

```python
from os_photonics import solve
job = solve(dict(task="guide", model="supplier_receiver"))["example"]
print(solve(job)["result"])
job["spectrum"]["rows"].append(dict(wavelength_nm=600, angle_deg=30,
                                    polarization="s", T=.8, abs_error_T=.01))
print(solve(job)["result"])
```

The synthetic front-side plate transmits 75% of 2 W at 600 nm and
30 degrees under unpolarized illumination. In local s and p, the
transmitted watts sum to 1.5 and neither exceeds 1. With 1 and 0.25 A/W
the net current can be 0.75 to 1.125 A. Both the 0.8 A floor and 1.2 A
saturation after 0.1 A dark remain unresolved. The added s measurement
restricts net current to 0.9675–0.9825 A and the band passes.

Supply [point spectra](spectra.md) from read_spectrum with passive_bounds=True.
Record incident side, specimen and collection geometry in source metadata.
Use one specimen, exact vacuum nm and signed incident angle. By default assume no
polarization conversion. Each band needs a detector and sampled rays as
in [coating_batch](coating_batch.md), without site or coherence fields.
Use R or T. No recipe, phase or absorption inferred. A detector calibration
from detector_csv.calibrate can be passed directly with added limits.

Each current bound uses a separate nonnegative weighted objective over
the passive s/p region from beam. Unknown response uses zero only for
the lower bound, and missing_max_A_per_W for the upper if available.
Response table rows also accept [bounded responsivity](coating_batch.md#bounded-responsivity--响应度误差界).
响应表也可指定响应度上下界。
missing_W bounds outgoing watts at missing detector settings including
the possible contribution from unsampled uncovered_W. absent_condition_W
counts sampled incident watts without a spectrum at that wavelength and
angle. No finite current ceiling is reported when affected watts could
be positive and the coefficient is unbounded. Use engineering margins
for numerical padding. Common scale intervals follow beam limits. Omit
comparison. Grades apply to each requirement separately. An unresolved
result does not guarantee a simultaneous feasible solution.

合成片从前侧以 30 度入射 600 nm 未偏振光 2 W。总透射 1.5 W，局部
s、p 分量各至多 1 W。响应为 1 与 0.25 A/W，故净电流为 0.75–1.125 A。
净下限 0.8 A 与加 0.1 A 暗底后的 1.2 A 饱和判定均未决。补入 s 测量后，
净电流收窄至 0.9675–0.9825 A，通过。

用 passive_bounds=True 导入点光谱，注明入射侧、样品和收集几何。单件、默认
无偏振转换，按真空波长和带符号入射角精确匹配。各波段按 coating_batch
给探测器和采样光线，略去测点与相干字段。无相位、吸收或配方推断。
用 beam 的无源约束联合计算各电流端点。缺响应只在下界取零，上界可指定
最大响应。missing_W 为缺响应出射功率区间，含未采样部分。无表格工况的
采样入射瓦数另列 absent_condition_W。共用倍率沿用 beam 限制，不传
comparison。判据需留数值裕量，各限分判，未决不保证同时存在可行解。

Set top-level source_scale to a positive closed multiplier interval
to [plan a common source setting](coating_batch.md#shared-illumination-setting--共用光源倍率).
This scales incident power, independently of the spectrum calibration.
顶层 source_scale 可对所有波段求共用入射功率倍率，与光谱标定倍率分开。

## Resolved output powers / 分偏振出射功率

```python
from os_photonics import solve
job = solve(dict(task="guide", model="supplier_receiver"))["example"]
job["spectrum"].update(resolved_outputs=True, rows=[
    dict(wavelength_nm=600, angle_deg=30, polarization="s",
         R_s=[.2,.2], T_s=[.1,.7], T_p=[.3,.6]),
    dict(wavelength_nm=600, angle_deg=30, polarization="p", T_s=[1,1])])
job["bands"][0].update(min=.6)
job["bands"][0]["detector"]["saturation_A"] = 2
print(solve(job)["result"])
```

Here polarization labels the incident state, s or p. Give one row per
sampled input with at least one of R_s, R_p, T_s, T_p. Suffixes label
outgoing local polarization. Use inclusive [low, high] fractions of
that input power. Omitted channels remain unknown. Each input has a
unit passive power budget across all four outputs. Use disjoint collected
powers. Do not include totals, common_scale or an unpolarized table row.
An unpolarized incident ray still splits equally. Detector rows now
select **outgoing** s or p at the original incident wavelength and angle.
A scalar on the ray applies equally to both outputs. absent_condition_W
counts missing input states, including one half of an unpolarized ray
when exactly one row is absent.

The synthetic example collects distinct modes. Its p input converts
fully to s. Its s input reserves 20% reflection. The largest current
uses 50% s and 30% p transmission for that input. Together the net current
lies in 1.175–1.575 A. These bounds use only per-input passivity for
incoherent illumination and a detector diagonal in output s/p. They do
not assert realizability as a single Jones matrix, or predict coherent
superpositions, analyzer interference, phase or heat.

表中 polarization 为入射 s 或 p，每个条件一行。四种出射分量至少填一种，
后缀为出射局部偏振，闭区间相对该入射功率归一化。只用不重叠的收集功率。
未填项按四通道合计不超过一限制。勿同时给总值、共用标定倍率或未偏振行。
未偏振光线仍等分。探测响应按原入射波长、角度和出射偏振查表。光线标量
对两出射分量相同。缺一个入射状态时未偏振光的一半计入缺工况瓦数。

合成例收集不同模式，p 全转 s。s 入射预留 20% 反射后，电流最大处透射
s 为 50%、p 为 30%，总净电流 1.175–1.575 A。仅考虑非相干照明、出射
s/p 对角探测与逐输入无源性，不保证单一 Jones 矩阵可实现，不能推断
相干叠加、分析器干涉、相位或热源。
