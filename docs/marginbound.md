# Continuous process margin / 连续工艺余量

```python
from os_photonics import solve
case = solve({"task": "examples"})["marginbound"]
print(solve(case)["result"])
```

Use a single stack with [design](design.md) targets, source, material limits
and bounds_nm. At every process point the thickness of layer i is
d_i f + u_i with f in scale_range (default [1,1]) and |u_i| bounded by
layer_radius_nm[i], front then rear. Substrate thickness stays fixed.
Only transparent propagating media and R,T targets are supported.
The finite sample list is exact as supplied. No interpolation to wavelengths
or angles between samples is implied. For a finite plate use the [rear
assumptions](bandbound.md). Nonzero coherence may leave unresolved bounds
because all return phases enter the enclosure.

At fixed angle and wavelength every phase is affine in the manufacturing
variables. The [affine reflection](bandbound.md) recursion retains the common
scale within each coating. For each target reduce the pointwise lower
margins by the requested mean or minimum. Different sampled wavelengths
may relax to different worst settings. Split the box having smallest lower
bound along the largest physical thickness excursion. Every midpoint and
the two global opposite corners use direct stack calculations.

minimum_margin brackets the minimum weighted margin over the whole box.
The upper end is realized by witness. weakest_box locates the smallest
remaining lower bound. decision distinguishes sufficient positive margin,
explicit failure and unresolved cases. status separately tests the bracket
width against tolerance. The search can stop at max_boxes. Floating point
cushions are used without directed rounding.

运行 [error_exchange.py](../examples/error_exchange.py) 可复核取整后的四层配方。
各层独立 ±4 nm 的连续偏差下，合成训练指标最小余量约为
[0.15269778,0.15271735]。单层反例见 tests/marginbound.cjs，
两个厚度端点都超过反射率阈值，而内部半波厚度处反射消失。
留出目标需单独计算，不能由训练余量推断。
