# Spectral purchases on curved products / 曲边工件的光谱补采

Run outside the checkout after installation with Node on PATH.

```sh
python -BI -m os_photonics.workflow --example drift_wafer > job.json
python -BI -m os_photonics.workflow < job.json > report.json
```

Use [the wafer registration](film_contour.md) and call
`film_yield.solve`. Each lot's `fields` is a list of at least two control
maps, one set of four coefficients per material per control. Each
coefficient varies with the shared normalized lot axis t in [0,1] as
the Bernstein polynomial of degree len(fields) − 1. Two maps reproduce
linear interpolation. Controls need not be attained. Restrict the curve
to each process interval by de Casteljau subdivision. Enclose all restricted
control maps over each registered footprint, then use their convex hull
layer by layer. Nonpositive control thickness anywhere in that rectangle
is unsupported even if the actual curve stays positive. Layer correlation
inside each subcell and the exact curved tile boundary in thickness bounds
are relaxed. The receiver uses spatial illumination moments as before.

For an optional common spectrometer drift, supply
`drift={"duration_s":60,"end_gain":[0.94,1.06]}`. Initial gain uses
`gain`. Every R or T row, including standards, quotes and holdouts,
has a registered `time_s` in this interval. Time labels describe acquisition
conditions, not purchase order. Purchases can release stored scans.
The positive gain is linear between endpoints. Intersect their joint
polygon with every observed gain strip, including hypothetical reading
bins in conditional planning with `reading_cells`. Thickness and detector
current have no gain factor. The branch gain is projected at the quote
time (at zero for an untimed thickness quote). Candidate standards
use role standard with a known stack, cost and halfwidth in normalized
reading units. They compete with witnesses under the same budget. A
reported conflict weight counts opposing definite decisions among boxes.
It is grid dependent and has no probabilistic interpretation.

For measured data first omit blind_csv and save the job, source revision,
purchases, forecasts and prediction_sha256 outside the checkout. Only then
open matching held rows and supply blind_csv and expected_prediction.
The digest includes registration, raw purchase strings, retained boxes
and forecasts. It detects a changed replay, not prior access or authenticity.
Changing platform or solver arithmetic can change the digest. Compare
per-box predictions under matching conditions. An overlapping interval
does not validate a particular material law. This example is synthetic.

同一工艺轴的多个控制图以 Bernstein 基函数组合，先对子区间细分，再对整格
包络。控制点无需落在曲线上，控制图的局部厚度必须为正。仪器增益在两个
端点间线性变化，跨批共享，在每次观测后裁剪端点可行多边形。时刻表示
已登记的采集条件，可按预算解锁库存读数。光谱标准与见证共同选购，
厚度和电流不乘增益。面积、照明和差分比值沿用原规则。分箱与逐层外包
会放宽结果，浮点计算未作严格向外舍入。实测先不传 blind_csv，保存输入、
版本、补采和预测摘要，再打开同件留出并传回 expected_prediction。摘要校验
复算一致性，不能证明此前未看过目标。示例为合成数据，不估计量产良率。

In drift_wafer the slit offset is 19.9–20.1 nm. Spectral quotes at
600 nm use resolve_process=true to enclose each axis cell over 16
subintervals. The initial four-part pass bound is 0–4. A standard alone
removes no conflict. With two purchases the worst remaining weight falls
from 576 to 48 by following the standard with spectrumA. To reproduce a
separate adverse configuration set width_nm to [10,30], width_cells to 8,
both witness ranges to [499.99,500.01], remove resolve_process and set the
standard time to 45 s. All 5184 conflict weight can remain. This changes
several inputs together and cannot isolate the cause.

示例在 600 nm 用 16 个工艺子区间包围见证响应。四件合格数初界 0–4，
单购标准无法减小分歧，两轮先选标准再选 A 批光谱，最坏剩余权重为
48。上述另一组合条件下保留 5184，未分离各项影响。没有修改验收阈值。
