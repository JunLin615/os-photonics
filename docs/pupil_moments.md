# What can finite spectral moments identify? / 有限谱矩的可辨识性

```sh
python -I -m os_photonics --python-example pupil_moments | python -I -m os_photonics.pupil_moments
python -I -m os_photonics --python-guide pupil_moments
```

Use pupil_moments.enclose with 2–4 offsets_nm in increasing order,
positive scale_nm and two laboratory mixture_axes in normalized Q,U,V.
knot_fractions are known integrated power fractions in unit-area
triangular hats. They sum to one in decimal arithmetic. Each knot
splits between its two polarization states. These are incoherent
mixtures. Use the same [normalized core Stokes moment conventions](pupil_spectrometer.md)
for limits. Include a source description identifying the assumed
calibration and signed response.

Give response_W in knot-major order, first state then second. Each
coefficient gives the signed response in watts for all the available
core power on one pure hat and state. fixed_W adds a known constant
such as an outside line or a threshold. Use one fixed linear readout
throughout, at a common reference plane, with uncertainty in the
response assessed separately. The solver bounds this affine functional
on the exact rational power polytope for the supplied decimal inputs.
It does not impose additional count measurements or optimize the pupil
mask. For those use pupil_joint.solve.

The installed synthetic example has zero Q moments of orders 0–2
and equal knot powers. The minimum splits the first knot as
(1/14, 5/28), the second as (1/4, 0), the third as (0, 1/4), and
the fourth as (5/28, 1/14). Swapping the two polarizations at every
knot gives the maximum. Both reproduce all three moments exactly
but yield opposite differential powers ±23/28000 W. The endpoint
records are rational strings. A zero width identifies the response,
which need not identify the underlying mixture. Inspect vertices for
uniqueness of the mixture. Incompatible limits produce no interval.

## Independent optical example / 独立光学算例

Run `python benchmarks/pupil_null.py` for the [registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226100593).
Reuse the synthetic high-NA film, pupil and .95 throughput of
[the three-instrument case](pupil_spectrometer.md). The 532 nm
anchor has offsets −24,−8,8,24 nm. Add 0, .25%, .5% or 1% power
at 690 nm within a 1 W budget. Only power and Q moments constrain
the core here. The independently integrated matrix responses are
fixed numerical inputs. Gaussian replay of every endpoint and a
floating-point linear program agree within 1e−10 W.

| Q orders centered on zero | Radius | Opposite signs | Width below .1 mW |
|---|---:|---:|---:|
| 0 | 0 | 4/4 | 0/4 |
| 0–1 | 0 | 3/4 | 0/4 |
| 0–2 | 0 | 1/4 | 0/4 |
| 0–3 | 0 | 0/4 | 4/4 |
| 0–3 | .002 | 0/4 | 0/4 |

With no red line, identical Q moments through order two admit
[−1.772,+.091] mW. Exact order three leaves −.84043 mW. These are
hypothetical calibration limits on a finite basis.

给定 2 至 4 个递增相对波长、归一尺度和实验室两种偏振态。各三角基
面积归一，结点功率份额十进制和须为一。每个结点的两种偏振非相干
混合，分配未知。谱矩沿用[带内功率约定](pupil_spectrometer.md)。
response_W 按结点和两偏振的顺序给出所有可用带内功率集中于该分量时
的有符号响应，fixed_W 表示固定贡献。线性响应系数假定已知，同一参考
面下另行评估响应误差。本入口只约束功率和谱矩，不附加计数或遮挡优化。

安装算例中，Q 零至二阶矩均为零，四个结点总功率相同。交换两偏振
可使差分响应从 −23/28000 W 变为 +23/28000 W。端点分配和矩均以有理数
字符串返回。零宽只表示读出唯一，需查看顶点数判断混合是否唯一。
独立膜系算例中，无红线时前三个矩相同仍可反号。加入精确三阶矩后
四例均满足 .1 mW 宽度要求。若四个矩各容许 .002 误差，四例仍能判号，
但宽度全部失败。此为有限基与假想先验下的合成比较。
