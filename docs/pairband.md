# Repeated pair enclosures / 周期膜角谱界

```json
{"task":"pairband","source":"synthetic secondary","low_n":1.45,"high_n":1.508,"pairs":160,"design_nm":532,"range_deg":[0,5],"high_scale":[0.999,1.001],"low_scale":[0.999,1.001],"polarization":"p","bands_nm":[[531.99,532.01],[550,551],[600,605]]}
```

Use `python -m os_photonics < request.json`. One to 10000 identical
high/low pairs between low-index half spaces. Both real indices are
constant. Each physical thickness equals design_nm/(4 n) times its
scale. low_scale and high_scale can vary independently but repeat across
the stack. range_deg is measured in the incident low-index medium.
Supply s or p and inclusive wavelength intervals in nm. Both layer
phases must stay in (0,π). No substrate back face, absorption, interface
roughness or dispersion. Default independent additive thickness error is zero.

Use Snell angles and phases δᵢ = 2π nᵢ dᵢ cos θᵢ / λ. For high/low
admittance ratio y and a=(y+1/y)/2, the pair half trace is
x = cos δH cos δL − a sin δH sin δL. The one-pair inverse transmission
excess is F=(a²−1) sin² δH. T=1/(1+F U_{N−1}(x)²).
The ratio increases with angle for s and decreases for p. Include y=1
when bounding a across Brewster incidence. Return admittance_ratio as
the values at the two angle endpoints, in that order.

Enclose x and F by interval products. Within |x|≤1 use
|U|≤min(N,1/√(1−x²)). Above unity in magnitude use monotonicity
of sinh(Ng)/sinh(g) at g=acosh(|x|), evaluated logarithmically.
Return upper T=1 if an interior polynomial zero has not been excluded.
Numerical padding is used without directed rounding. The calculation
can overestimate transmission uncertainty. [Tests](../tests/pairband.cjs)
compare the ordinary film recursion and the matched p-admittance limit.

运行 [relay_angle.py](../examples/relay_angle.py) 并传入
[二向色镜导出的 envelope.json](envelope.md)。只改变二级膜入射范围，
保持 160 对重复层，分别约束两种材料的厚度倍率。两个偏振和所有
550–900 nm 连续区间共同给出信号下界。0–5° 有共同曝光，
0–6° 的包络不足以确认。第三项用具体成品和 10° 激发光线直接求解，
并检查最短 0.1 μs 内仅激发光的平均电荷是否已超过 20000 电子。
6° 包络不足不等同于 6° 已有实际失败工况。无真实样机或测量数据。

## Independent layer errors / 逐层独立厚度误差

layer_radius_nm adds a symmetric absolute deviation to every physical
thickness **after** the common material scales. Each sign and magnitude
can differ. nominal reports the bounds without that deviation. half_trace
still describes the repeated nominal pair. No probability law is used.

In the low-index power basis a lossless pair M has determinant one and
SU(1,1) form. For off-diagonal magnitude b the spectral norm is
√(1+b²)+b and T=1/(1+b²). Changing both phases by at most u and v
perturbs each pair by at most ε=max(y,1/y)(u+v) in spectral norm.
This follows by telescoping the two unitary phase rotations between
the two high/low basis changes. Their condition factor is max(y,1/y).

At a fixed setting put g=acosh(max(1,|x|)). Bound every run of j≤N
nominal pairs by ‖Mʲ‖ ≤ C exp(jg). A uniform C is √(1+m²)+m with
m=N√Fmax, replacing N by min(N,1/√(1−max|x|²)) strictly inside the
pass band. In a stop band one can also use C=max(1,√Fmax/sinh(gmin))
by bounding bⱼ ≤ C sinh(jg). Expand the ordered perturbed product.
Each term containing k errors leaves k+1 nominal runs. Summing all
placements bounds the norm difference divided by exp(Ng) by

    scaled_error = C [(1+C ε exp(−gmin))ᴺ − 1].

Use this bound on the scaled off-diagonal magnitude. For |x|≥1,
exp(−Ng)|U| is a decreasing sum exp(−g)+exp(−3g)+…+exp(−(2N−1)g).
Use interval endpoints before restoring exp(Ng). A divergent numerical
upper estimate returns null for scaled_error and [0,1] for T.
The bound may be loose, particularly near a band edge.
Tests enumerate all 256 error signs for four pairs at three wavelengths.

原方案的 10° 具体反例在最短曝光内仅激发光就产生约 38487 电子。
`python examples/relay_angle.py envelope.json` 再比较逐层误差。
160 对、0–5° 时，±0.005 nm 的保守信号下界跌破 70%，即使曝光
窗口仍存在。把设计波长移至 536 nm 并取 210 对，0–10° 分五段后，
±0.001 nm 的独立半径仍可同时保证曝光和 70% 指标。该极小数值
仅用于检验算法，尚无任何工艺证据支持其可制造性。
