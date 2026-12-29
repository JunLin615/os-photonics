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
roughness, dispersion or pair-to-pair fabrication drift.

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
