# Continuous coating response inside a pupil pixel / 像素内连续膜系响应

Run `python benchmarks/pupil_film.py` after installation. The Python
entry point takes keyword arguments. Send the same request as JSON
to `python -m os_photonics.pupil_film`.

```python
from math import sqrt
from os_photonics.pupil_film import bounds
cell = dict(u=[.62,.78], v=[-.04,.04])
layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15,1.45]*8]
request = dict(source="synthetic air pupil", target_nm=532, pilot_nm=600,
               stack=dict(layers=layers, substrate_n=1.52),
               target=[dict(cell, polarization="p", incident_W=1)],
               pilot=[dict(cell, reading=[.5,.5], gain=[1,1], offset=[0,0])],
               shift_u=[-.003,.003], shift_v=[-.001,.001], chromatic_error=0,
               tiles=[8,1], angle_panels=16, panels=4)
r = bounds(**request)
print(r["fraction"], r["low"]["fraction_range"], r["high"]["fraction_range"])
```

## What can one pixel tell us?

This synthetic pump illuminates a rectangular part of the air pupil.
The transmission of the central direction (0.70,0) is 3.51632%.
A monitor pixel reports 50% survival averaged over its area before
the filter. Two masks compatible with that reading have the following
transmitted fractions of surviving pump watts.

| Mask | Pilot shift (u,v) | Enclosed fraction | Independent midpoint replay |
|---|---|---:|---:|
| low | (−0.003,−0.001) | 1.79271–2.69422% | 2.43033% |
| high | (+0.003,−0.001) | 4.75466–7.29575% | 6.24555% |

The conditional intervals for these masks lie on opposite sides of
4%. The benchmark separately multiplies 16 characteristic matrices
with p admittances at each of 160 × 80 area midpoints. It also checks
the original pilot reading including area outside the target. That
quadrature is a diagnostic. The mask intervals use continuous angular
enclosures. No measured accuracy or actual aperture is inferred.

## Input model and computation

Use [the translated monitor model](pupil_shift.md) for power density,
gain and offset intervals, subpixel shading, chromatic mean error and
shared translation. Replace target T with local polarization s or p.
Each target rectangle has uniform unmasked watts per projected area
du dv and a fixed local polarization label. This is angle-dependent
polarization in laboratory axes. Sum incoherent ray powers. Use
air incidence (incident_n omitted or numeric 1), positive z toward
the first layer, and one shared [anglebound](anglebound.md) stack
at target_nm in vacuum. The pilot monitors only pre-coating survival.
Require lossless media and propagation away from cutoff and grazing.
No uncertainty in indices, layer thicknesses, source density or
wavelength is included. Diffraction, detector blur and polarization
mixing are outside this model.

Partition each target into tiles=[nx,ny], default [1,1]. Divide
incident watts exactly by nx ny, retaining the original pilot pixels.
The nearest point of a tile to the origin and its farthest corner
give the extrema of sin θ. Expand the converted angle interval by
10⁻¹⁰ degrees and split it uniformly into angle_panels pieces (default
16). On every piece use the complete reflection-disk power enclosure
and pad the transmission by 10⁻⁹ within [0,1]. A unit-ceiling test
can remain unresolved. Its interval still applies, including [0,1]
when uninformative. No sampled peak replaces an interval. This uses
ordinary double precision in the film and angle kernels without
certified directed rounding.

For any fixed mask and shift the denominator does not depend on the
film. Replacing each tile's transmission everywhere by its minimum
bound or maximum bound encloses the ratio for that mask. Pass both
sets through the area optimizer. The lowest lower and highest upper
results, including the continuous registration allowance, give the
outer fraction interval. To find a feasible low mask, minimize the
upper surrogate on the shift grid. For a high mask maximize the
lower surrogate. Replay both envelopes on each fixed mask to get
fraction_range. These are feasible configurations, with no claim that
they attain the true extremes. If their intervals overlap, further
evidence may be needed. Use the status and dark_not_excluded rules
of the translated monitor.

The rows array lists target_index, angle_deg range and T range for
each tile in target order, then increasing v, then increasing u
fastest. Witness keep indices address this flat array, with −1 still
denoting area outside the target. The reported survival on each
intersection may be realized as a constant gray attenuation.

With one tile the outer range is 0–10.92032%. With eight tiles and
2 then 4 translation panels per moving axis it is 1.45985–7.97595%
then 1.64149–7.60478%. Increasing the number of tiles can enlarge
the registration allowance because each tile edge contributes
separately. Refine panels alongside tiles and check angle_panels
separately. Rounded table values are for display.

## 中文

沿用[二维平移模型](pupil_shift.md)的像素平均读数、增益、零偏、
跨谱线误差和方向余弦位移。每个目标矩形给出未遮挡瓦数和局部 s 或 p，
在投影面积上均匀照明，各方向非相干叠加。全瞳共用空气侧入射、
沿正 z 排列的无损膜系。两条波长均为真空 nm。辅助光只监测膜前保留比例。
要求全角域远离掠射与截止，不含厚度、折射率、波长、衍射或探测器模糊误差。

每个目标矩形切成 nx × ny 块，保持原辅助像素的平均约束。由离原点最近点
和最远角点求整块的入射角范围。每段调用[角度界](anglebound.md)，
使用整个区间的功率上下界。将整块分别替换成透射下界和上界，再求遮挡
与配准范围。fraction 是连续位移外界。low 是使透射上估较低的可行遮挡，
high 是使透射下估较高的可行遮挡。各自的 fraction_range 由同一遮挡
在两组膜系界下回放。keep 的下标对应 rows，顺序为目标区、v、u，
其中 u 变化最快。−1 仍指目标外区域。

上述合成算例的中心方向透射率为 3.51632%。同一 50% 辅助像素读数
允许两组遮挡，其透射范围分居 4% 两侧。独立特征矩阵和二维中点积分复算
得到 2.43033% 与 6.24555%。加细目标分区会增加参与位移外界的边数，
应同步检查平移网格密度。浮点角度界未经形式化舍入证明，结果没有实测含义。
