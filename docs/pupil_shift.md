# Shifted pilot pixels / 跨波长非同心瞳面

`from os_photonics.pupil_shift import bounds` accepts the fields below
as keyword arguments. Or pipe this JSON to `python -m os_photonics.pupil_shift`.
After installation run `python benchmarks/pupil_shift.py`.

```json
{
  "source":"synthetic air pupil, +z incidence, x and y direction cosines",
  "target_nm":532,"pilot_nm":600,
  "target":[
    {"u":[0.62,0.70],"v":[-0.04,0.04],"incident_W":0.5,"T":0.005},
    {"u":[0.70,0.78],"v":[-0.04,0.04],"incident_W":0.5,"T":0.085}
  ],
  "pilot":[
    {"u":[0.62,0.70],"v":[-0.04,0.04],"reading":[1,1],"gain":[1,1],"offset":[0,0]},
    {"u":[0.70,0.78],"v":[-0.04,0.04],"reading":[0.7,0.7],"gain":[1,1],"offset":[0,0]}
  ],
  "shift_u":[-0.003,0.003],"shift_v":[-0.001,0.001],
  "chromatic_error":0,"panels":16
}
```

## Model and limits

The [sector model](sector_pupil.md) assumes a constant mask in each
pilot sector. A camera can instead constrain only a pixel average.
Here an unknown scalar intensity mask can vary arbitrarily within
each pixel. Use a sine pupil in air, u=sinθ cosφ and v=sinθ sinφ,
with one common frame. Specify separate axis-aligned rectangular
partitions within the unit disk. Gaps are allowed. Each target cell
has constant incident power density in du dv, total unmasked watts
incident_W and constant coating transmission T for its incident side,
polarization and vacuum wavelength target_nm. Convert power per solid
angle before use, since du dv = cosθ dΩ. Sum powers incoherently.
The ratio of interest is transmitted watts divided by watts surviving
the stop just before the coating. The model omits diffraction, blur,
magnification, field coherence and within-cell changes of T or source
density. Refining registration does not bound these errors.

Assume uniform known pilot illumination over each pixel at vacuum
wavelength pilot_nm. Use [the same gain and offset inversion](sector_pupil.md)
for readings normalized to the unmasked pilot signal. Apply
chromatic_error to the **area mean** survival in each pixel. Supply
jointly valid independent ranges, with provenance in source. Add a
common (shift_u,shift_v) to all pilot rectangles to put them in target
coordinates. Each shift interval must lie in [−2,2]. Parts outside
the illuminated target still count toward the monitor average. The
mask there is unconstrained except by that average. Target area outside
all pilot pixels has free survival in [0,1].

At each fixed translation intersect pilot and target cells. To maximize
the signed power residual s Σ Pᵢ (Tᵢ−r), use s=1 for the upper ratio
and −1 for the lower. Pᵢ is surviving power. Fill each pilot pixel
with open area in descending order of s times local power density
times (Tᵢ−r). Fill nonnegative terms up to the permitted maximum,
then only enough negative terms to reach the minimum. Assign zero
score to area outside the target. Each area allocation is realizable
by a mask. Start r at the opposite extreme of T and replace r with
the resulting ratio. Until the optimum the best residual is positive,
so the ratio improves strictly among finitely many vertices. Break
ties in favor of illuminated area to handle admissible darkness.

For continuous uncertainty use a uniform grid with panels subdivisions
per moving axis. Take r at the optimum of one grid point and let h,k
be half the grid spacings. For a target cell of widths a,b, at most

    Eᵢ = incident_Wᵢ [1 − max(0,1−h/a) max(0,1−k/b)]

watts can change between this point and any displacement in its
nearest grid region. In mask coordinates this is the power in one
rectangle outside its intersection with the translated copy. The two
exclusive strips have equal area and opposite signs. All feasible
masks in these coordinates are independent of the translation.
Thus the signed residual at r can increase by at most Σ Eᵢ |Tᵢ−r|.
Divide by the minimum grid-point surviving watts minus Σ Eᵢ to bound
ratio change. If this denominator is nonpositive, fall back to the
local T range for that region. At fixed displacement no padding for
translation is needed. Arithmetic uses rational decimal inputs as in
the sector model. The final fraction endpoints take one float step
outward within [0,1].

The output fraction is an **outer** interval. The low and high
objects give attained grid witnesses with rounded values. For each
witness, keep lists one group per pilot pixel in input order, then one
per partially or fully unmonitored target cell in target order. Each
pair [target index, survival] applies to the corresponding intersection
or free area. Index −1 denotes space outside the illuminated target.
Multiply each area by its survival and incident density to replay.
retained is relative to original target watts. dark_not_excluded warns
that the positive denominator is conditional. All-dark fixed input
gives dark. With uncertain shift and no bright samples, expect
unresolved. An impossible calibration gives incompatible.

## Synthetic checks / 合成检查

A single pixel covering the two target cells and reading exactly
0.85 permits 3.79412–5.20588% leakage even at perfect registration.
The two pixels above at zero shift give 3.79412%. For the specified
shift box the sampled witnesses attain 3.65289% and 4.02721%. At
2, 8 and 16 panels the outer upper limit drops from 4.15254% to
4.05793% and 4.04252%. Both sides of 4% are feasible regardless
of that numerical gap.

The second check uses two air-side film calculations at sinθ=0.66
(local s) and 0.74 (local p) with eight high/low pairs into n=1.52.
Hold these responses constant on their cells, use 0.4 and 0.6 W,
both readings 7/8 and shift (+0.02,+0.04). Each monitor covers eight
equal tiles. Enumerating the one blocked tile in each pixel and
nine free binary tiles gives 32,768 assignments. The extrema
1.69046% and 4.91126% agree with the continuous area allocation.
This checks the masking calculation only.

在空气正弦瞳面使用方向余弦 u、v。两个波长的矩形分区可不同。
每个目标区在投影面积上入射功率密度均匀，给出光阑前瓦数及固定的
偏振、入射侧对应的功率透射率。辅助光逐像素均匀照明，沿用扇区模型
的读数、增益及零偏区间。chromatic_error 限制两波长的像素平均保留
比例之差。全部辅助像素共同平移到目标坐标。像素内部可任意重排遮挡，
目标外面积仍计入读数，监测范围外的目标区域可任意遮挡。

固定平移时按单位面积的带符号功率残差排序分配开放面积，迭代到比值
不再变化。连续平移时按最近网格点估算矩形重叠损失，用上式约束残差
变化。fraction 是外界，low 和 high 是实际可达的网格见证。keep 先按
辅助像素排列，再列未覆盖区域，每项为目标下标和保留比例，−1 表示
目标外。dark_not_excluded 表示无法排除全暗，范围仅对非零幸存功率
有效。上述例子在精确配准下可判定低于 4%，加入二维偏移后已有可行
配置超过 4%。加密网格不能消除未知遮挡，也不能涵盖角度采样、膜系、
相干性或仪器误差。所有数据均为合成。

When the film response varies across a target cell, use
[continuous coating bounds](pupil_film.md).
像素内透射率随角度变化时可用[连续膜系界](pupil_film.md)。

### Shared edges / 公共边界

Optional `combine_edges=True` in bounds also applies to
[pupil_film](pupil_film.md) bounds and select. The default keeps
the original separate rectangle estimates. For a trial ratio r set
g to incident density times (T−r) on each tile and zero outside.
Use just the incident density for the surviving power calculation.

Translating g preserves its integral. Hence multiplying the difference
by any mask in [0,1] and integrating gives magnitude at most **half**
its L¹ norm. Along a line parallel to u the integral of the absolute
difference is at most the translation length times the sum of the
absolute jumps. Shift along u then v and apply the triangle inequality.
For half grid spacings h,k the resulting allowance is

    (h Σ vertical length × |jump| + k Σ horizontal length × |jump|) / 2.

Sum signed jumps on coincident edge segments **before** taking absolute
values. Split partially overlapping segments at every endpoint. Include
the outer boundaries against zero. Take the smaller of this allowance
and the previous rectangle sum for the residual and for surviving
power separately. Identical neighbors now cancel, even with arbitrary
mask variation. This does not address variation within a film tile,
which requires separate transmission envelopes.

可选 combine_edges=True 在试探比值下先合并共线边上的带符号功率密度
跳跃，按端点分段后再取绝对值，外边界对零计算。平移不改变全平面积分，
故任意保留比例在零到一之间的遮挡，最多截获差值绝对积分的一半。按
两个轴分别估算，将上式和原逐块界取较小者。幸存瓦数同样处理。默认值
保留原计算，便于复查预登记实验。
