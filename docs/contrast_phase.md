# One material parameter and arm phase / 单个材料参数与双臂相位

For a second-degree field expansion, vary the index perturbation along
one affine line. Both scattered intensity and extinction then have
degree at most four in the real line parameter. For two coherent arms
they also have only the constant and first harmonic of relative phase.

```python
import numpy as np
from os_photonics.contrast_phase import bounds, evaluate

t = np.linspace(0, 1, 5)[:, None]
phi = np.arange(4)*np.pi/2
samples = abs((t-.31)**2 + .8*np.exp(1j*(phi-.21)))**2
print(evaluate(samples, .73))
print(bounds(samples, 0., .5, depth=5))
```

Give five equally spaced parameter rows including both ends. Each
row uses phases 0, π/2, π and 3π/2 in that order. Additional axes
can carry several real observables with their own units. For each
parameter subinterval the quartic is a convex combination of five
Bernstein coefficients depending on phase. Bound every coefficient
over the phase arc using its sinusoid. The lowest minimum and highest
maximum give outer bounds. Both end coefficients are actual parameter
values and give inner bounds. Each subdivision halves all intervals
by de Casteljau averaging. Cost grows as 2**depth. This assumes the
polynomial model. Five readings alone cannot establish that model.

对折射率扰动沿一条直线变化的二阶场，用五个等距参数点（含两端）
和四相位重建四次观测量。相位顺序为 0、π/2、π、3π/2。每片的
五个 Bernstein 系数逐个求相位极值，凸组合给外界，片端给内界。
深度每增一，区间数翻倍。原单位逐分量保留。需要二阶场假设，
仅五组读数无法证明。内外界不含浮点误差和模型截断误差。

[Registered synthetic check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8237818803)
after installing NumPy, SciPy ≥1.15 and this package:

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -I tests/contrast_phase.py
python benchmarks/jones_contrast.py >contrast.jsonl
```

Use [the fourfold 176/461 nm case](winding_green.md) with all index
perturbations scaled together by 0.9 to 1.1. At each Green order
(17, 19) scale field degree j by the j-th power of the multiplier.
Compare 4 and 32 pieces. The printed range uses order 19 and 32 pieces.
For π/2 ± 0.4 rad the sideband interval spans about 4.805 to
7.508 × 10⁻¹⁹ W. All six windows give negative axial force. Torque
is positive for both π/2 windows and has unresolved sign in the other
four. The outer and inner extrema agree numerically. Neither includes
roundoff or omitted scattering orders.

Independent shell iterations at orders 15 and 17 test multipliers
0.937 and 1.083. All 12 window pairs pass the original endpoint
tests at fixed multiplier. The largest relative error is below
1.44 × 10⁻⁶. All held windows lie inside the predicted joint
ranges. The two probes cannot establish coverage for every material.

合成剖面的折射率扰动共用倍率 0.9 至 1.1。Green 阶 17 和 19、
4 和 32 片，输出取高阶细分。π/2 ± 0.4 rad 窗侧带约为
(4.805 至 7.508) × 10⁻¹⁹ W。六窗轴向力为负，π/2 两窗力矩
为正，另四窗符号未决。末档内外界数值重合。独立球壳阶 15、17
留出倍率 0.937 与 1.083，12 项在固定倍率下均达原端点要求，
也均落在共同包络内。未证明所有材料均覆盖，保留直接体素失败。
