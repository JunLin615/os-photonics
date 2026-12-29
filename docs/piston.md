# Moving mirror exposure / 运动镜面干涉曝光

```python
from os_photonics import solve
q = solve({"task":"examples"})["piston"]
print(solve(q)["result"])
```

Equal coherent arms, normal reflection from a spatially uniform piston,
constant sum rate in photoelectrons per second. The reference phase is
fixed. time in seconds and displacement in nm are paired in history_s_nm.
Identify source, clock, and frame including the zero plane. Positive z
is away from the source. A reflection adds 2z to path length. For
exp(−iωt), integrate exp(i 4πz/λ) over the rectangular window_s. The
mean is C, reported as coherence [real,imaginary]. theta_rad adds to the
signal phase. The complementary fractions are (1 ± Re(exp(iθ) C))/2.
expected_e are both unrounded expected readings before subtraction.
No random draws, saturation, dead time or background are included.

Clip every linear segment to the shutter, then multiply its duration by
exp(iφmid) sinc(Δφ/2), sinc(x)=sin(x)/x. The zero limit is one.
An uncovered window or missing linear motion model is unresolved.
Only the declared interpolant is integrated. No temporal aliasing bound
can be inferred from the samples alone. Use local time and displacement
origins to avoid precision loss.

在合成例中，633 nm，曝光 0 至 1 s。三角波范围 ±158.25 nm。
功率和固定为每秒一百万电子。两臂相位差随时间变化，两输出期望
读数各 500000。若先平均位移，错误预测正端占比为 1。
同样零均值、位移 RMS 91.36568 nm 的正弦波峰值为 λ/√24，
C 为 J₀(π√(2/3)) 约 −0.0802061，正端仅 0.459897。
只保留可见度绝对值会把正负端互换。运行
`node tests/piston.cjs` 对照独立级数、移位快门和运动反号。
