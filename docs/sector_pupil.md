# Azimuth-resolved pupil monitor / 方位分区光阑监测

Use `from os_photonics.sector_pupil import bounds` and call
`bounds(**request)` or pipe the following request to
`python -m os_photonics.sector_pupil`. Run
`python benchmarks/sector_pupil.py` from an installed checkout for
the calibration budget and an independent angular check.

```json
{
  "source":"synthetic normalized pilot, positive azimuth from x toward y",
  "target_nm":532, "pilot_nm":600,
  "rotation_deg":[-20,20], "chromatic_error":0.01,
  "rings":[{
    "angle_deg":45,
    "target":[
      {"end_deg":180,"incident_W":0.5,"T":0.005},
      {"end_deg":360,"incident_W":0.5,"T":0.085}
    ],
    "pilot":[
      {"end_deg":180,"reading":[1,1],"gain":[0.99,1.01],"offset":[-0.005,0.005]},
      {"end_deg":360,"reading":[0.7,0.7],"gain":[0.99,1.01],"offset":[-0.005,0.005]}
    ]
  }]
}
```

## Model

Estimate target watts transmitted through a coating divided by target
watts surviving an upstream scalar stop. Both wavelengths are in vacuum
nm. Each distinct polar angle in (0,90] represents one ring, with the
same radial registration for both lines. Each partition starts at 0°
and ends at 360°. Target incident_W includes the angular quadrature
weight and is **before** the stop. Require positive watts uniform per
azimuth degree within each sector and a fixed local power transmission
T in [0,1] for its incident side and polarization. Use incoherent powers.
There is no phase information or diffraction by the stop.

The pilot measures local survival before the coating. Normalize to
the known unmasked pilot signal at each position. In each pilot sector
the true normalized reading is g m + b where g>0, m in [0,1] is the
pilot survival and b is the normalized offset. Supply closed intervals
for reading, gain and offset, independent within and across sectors.
Record the calibration and illumination assumptions in source.
Intersect [(reading_min−b_max)/g_max, (reading_max−b_min)/g_min]
with [0,1]. An empty intersection returns incompatible and the
zero-based pilot_index. Expand each feasible interval on both sides by
chromatic_error in [0,1] and clip to [0,1] for target survival.
This is an absolute change, one constant per pilot sector.

Rotate this whole pattern toward **increasing target azimuth** by
one angle from rotation_deg within ±360°. A gap or overlap between
polar rings, magnification, a moving stop or within-sector variation
would need another model. Correlated calibration errors can give
tighter limits. Supply simultaneous intervals for a joint coverage
claim. These computations assign no probabilities.

For pilot sector i, integrate the target incident and transmitted
power densities over its rotated arc to obtain Pᵢ and Qᵢ before masking.
The ratio is Σ mᵢ Qᵢ / Σ mᵢ Pᵢ with target survival mᵢ.
Between successive coincidences of pilot and target edges the overlaps
are affine in rotation. For each fixed nonzero mask the ratio is thus
monotone or constant there. Test the union of all rings' coincidences
and the interval ends. At each angle start at the lower mask bounds.
For the maximum, raise sectors to their upper bounds in decreasing
Qᵢ/Pᵢ order until the next sector no longer raises the ratio. Every
raised sector now has local transmission at least the result and
every remaining sector at most that result. No allowed weight change
can increase the ratio. Reverse the order for the minimum.

Inputs use rational arithmetic on the decimal strings of Python numbers.
The reported fraction interval expands float endpoints by one step
toward 0 and 1, respectively. The witnesses low and high are rounded
for display. Their keep arrays and keep_intervals follow input ring
then pilot order. retained is the surviving fraction of original target
watts. A wholly blocked pupil returns dark. If dark_possible is true,
the reported bounds condition on positive surviving power. This is
a discrete model. The outward step does not cover input rounding,
coating error or angular discretization.

## Synthetic checks / 合成对照

For the [two sectors](voxfocus.md#two-sectors-at-one-radius--同一半径的两个扇区)
with exact calibration and no chromatic change, the maximum at a
symmetric rotation allowance d ≤ 180° is (0.03225+0.012 d/180)/0.85.
It reaches 4% at 26.25°. With d=20°, the cumulative budget is

| Gain half-width | Offset half-width | Chromatic error | Maximum leakage |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 3.95098% |
| 0.01 | 0 | 0 | 3.98118% |
| 0.01 | 0.005 | 0 | 3.99954% |
| 0.01 | 0.005 | 0.01 | 4.03620% |

A separate benchmark uses 40° and 50° rings, air incidence on eight
high/low film pairs into n=1.52 at 532 nm, with local p then s sectors.
The two annular weights scale as sin³θ and split 70/30. For the shared
rotation range [−55°,65°] the low and high results are 3.58511% at
−29° and 4.23806% at 65°. Independent one-degree midpoint integration
at every integer rotation and all 16 mask corners reproduces both.
All edges are integral in this check. It tests the pupil algorithm,
not the film kernel or a continuous radial illumination model.

每个极角代表一圈。两条真空波长共用径向配准，方位分区可不同。
按递增的 end_deg 从零排到 360°。目标扇区给光阑前瓦数及给定入射侧、
偏振下的局部功率透射率，区内每度入射功率恒定。各方向非相干相加。
辅助光在膜前逐区测量，用各区已知无遮挡读数归一化。读数等于正增益
乘保留比例再加零偏。各区误差独立，先反解辅助光保留区间，再按
chromatic_error 扩展到目标波长。填明 source 中的校准和照明依据。
若校准区间矛盾，返回 incompatible。全暗返回 dark，若允许全暗，
区间只适用于幸存功率为正的情形。

所有环共用同一连续转角，正方向朝目标方位角增大方向。相邻边界对齐
事件之间，固定光阑的分子和分母均随角度线性变化，只需检验各环对齐事件
的并集和区间两端。按局部透射率排序求每个角度的极值。keep 按输入环、
辅助扇区顺序给出目标波长保留比例。retained 是相对原始入射的幸存比例。
泄漏以幸存功率为分母。上表依次加入增益、零偏和跨波长偏差，末行已不能
判定是否低于 4%。另用两圈高角度膜系逐度枚举全部 16 个角点，最小值出现在
转角区间内部。以上均为合成对照，不含径向错位、扇区内变化、光阑边缘衍射、
膜系误差或实测证据。

For pixel averages with unknown internal shading and two-axis
chromatic decenter, see [shifted pilot pixels](pupil_shift.md).
辅助像素只能给出平均保留比例时，可另用[二维平移模型](pupil_shift.md)。
