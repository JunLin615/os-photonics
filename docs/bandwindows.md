# Overlapping spectral windows / 重叠光谱测量窗

```python
from os_photonics import solve
q = solve({"task":"examples"})["bandwindows"]
for n in [1, 2, 3]:
    print(solve(dict(q, readings=q["readings"][:n]))["result"]["mean_T"])
```

Every reading is a mean transmitted power fraction under a **uniform
vacuum-wavelength** response within range_nm. Use the same specimen,
instrument configuration, angle_deg and polarization for all readings and
the target. Supply provenance (kind, source, specimen, instrument), unique
ids, T and absolute error limits abs_error_T. Standard uncertainties from
[spectra](spectra.md) do not automatically define bounds. Use a positive
target width. No interpolation, assumed spectral smoothness, coating design
or phase information is needed. Only passivity 0 ≤ T ≤ 1 is imposed.

At all window endpoints define F(x) as the integral of T up to x in nm.
Each pair of adjacent knots constrains the increment between zero and
the spacing. A reading supplies lower and upper limits on another increment.
Encode each F(j)−F(i) ≤ c as a directed edge i to j of length c.
Shortest paths from the target start give upper limits on all differences
from that start. These distances themselves satisfy every edge, hence
attain the upper endpoint. Swap ends to attain the lower endpoint.
Negative cycles indicate inconsistent data or numerical failure.
The two segment_T lists give piecewise constant witnesses between
knots_nm. active_ids lists tight readings at each witness. A tight reading
need not be essential. guard_nm pads integral limits for floating point.
Roundoff can still affect narrow windows. No smooth physical film is
claimed to realize either mathematical witness.

合成例均为 45° p 偏振。531–533 nm 的平均透射率为 0.0100±0.0001。
仅此记录，531.99–532.01 nm 内的平均透射率可以是 0 到 1。
增加 531–532.01 nm 的同值记录，上限降为 0.51005。再增加
531.99–533 nm 的同值记录，上限降为 0.0301。独立复核可将两个
1.01 nm 窗的积分上限相加，减去 2 nm 窗的积分下限，再除以 0.02 nm。
`node tests/bandwindows.cjs` 逐窗回代两个极端响应，并检查矛盾记录。

带宽、波长轴、偏振、角度或线形误差需另行处理。对无穷窄谱线，
有限宽平均值本身不能限制单点泄漏。未覆盖波段仍保留无源范围。
