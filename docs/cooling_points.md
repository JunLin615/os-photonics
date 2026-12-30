# Pulsed point heating / 脉冲点热源

Install NumPy for the calculation. The bundled example and this guide
also work without it. In that case solve and the CLI report
missing_dependency with an empty list of gates.

```sh
python -m os_photonics --python-example cooling_points | python -m os_photonics.cooling_points
```

Call os_photonics.cooling_points.solve with the example fields.
Supply a source description, positions points_m in [0,length_m]³,
and one nonnegative integrated power_W in watts per point.
Use a homogeneous cube with conductivity_W_mK and volumetric heat
capacity capacity_J_m3K. The z=0 face stays at bath temperature and
all others are insulated. Each receivers_m box has three [low, high]
intervals in x,y,z in metres. Spatial coordinates use the cube origin.
Translate a centered optical rule before submitting it.

Each history row [a,b,g] applies g times the listed powers from −b
to −a seconds, 0 ≤ a < b and g ≥ 0. Start at bath temperature and
add overlapping pulses. Omit history for a steady load switched off
at zero. total_W is the unscaled sum. energy_J integrates all pulses
and is null for steady heating. Each gate [t,d] starts at positive
time t after zero and averages over d seconds. Use d=0 for an instant.
Optional offsets_s delays each receiver by its own nonnegative time.
Read start_s, rise_K above bath and the series truncation bound tail_K
in input receiver order. Increase order (terms per axis) to check
the bound. Computed does not guarantee positive estimates or meet a
particular accuracy budget. Save the input with the output.

The source distribution stays fixed. No optical conversion, finite
detector response, timing uncertainty, quadrature or floating-point
error is included. See [independent checks](winding_green.md).

以立方体角点为原点，底面恒温、其余绝热。每个点输入积分瓦数，
每个接收区输入三轴上下界。history 每行给出距零点的近端秒数、
远端秒数和非负功率倍率，重叠累加。省略表示稳态关断，能量返回
空值。gates 每行为正起始秒数和非负曝光秒数，零宽度为瞬时。
offsets_s 为各接收区的额外延时。按接收区顺序读取实际起点、
平均温升及谱尾界。需单独判断精度，未包含浮点、光学、仪器误差。

## Shared time scale / 共用时标

For finite pulse histories use the Python functions in cooling_clock.
Pass the points, powers, receivers, thermal properties and order to
prepare. Supply its result as prepared to envelope together with
history, gates, offsets_s and a fractional radius r in [0,1).
All times, including pulse endpoints, exposure widths and delays,
scale by the same f=1+δ for |δ|≤r. Power levels stay fixed so energy
changes with f. Different thermal configurations require fresh tables.

Modes with equal i²+j²+k(k+1) share a decay rate. For each grouped
rate λ and pulse [−b,−a], use the difference of exponentials at
ages start+offset+a and start+offset+b. For positive gate width d,
subtract the same terms delayed by d and divide by λd f. Expand the
exponentials in δ to degree five. For u=λ times age the absolute
remainder per exponential is bounded by exp(−u(1−r))(ur)⁶/720.
Divide its weighted sum by at least 1−r for finite gates. Add the
shell bound at the earliest start including the scaled receiver delay.

Evaluate the final axis of coeff in ascending powers of δ, divide
rows marked divided by f and use error_K as the absolute remainder.
deviation(model) bounds change from the computed center. An exact
nominal temperature would need its own tail. deviation(model, reference)
bounds the difference at a common clock by subtracting coefficients
before taking absolute values. Match gate and receiver order. For
independent clocks add both deviations and the absolute center gap.

Run `python -I tests/cooling_clock.py` and
`PYTHONPATH=$PHYSICS python examples/heat_clock_scale.py < inscribed.jsonl`
using [the earlier inputs](winding_green.md).
[Registration K](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8233444265).
Use x, history Q and 12 staggered receivers. At radii 1e−5, .001, .01
the absolute bound meets 1e−12 K for 6, 0, 0 of 36 readings for each
rule. Independent clock comparison resolves none. Shared-clock
differences from the full 53 angles meet the budget in all 36 for
both 9 and 17 angles at every radius. Largest bounds are 4.40e−13
and 8.60e−14 K, respectively. Direct order 56 versus order 48
expansion at four offsets per radius shows excess up to 3.34e−19 K
after tails, inside the numerical check allowance 1e−18 K.
The direct replay shares modal grouping. Separate point sums check
the grouping on a small case. No rounding enclosure is included.

同一时标误差同时作用于发热和读出全部时间，功率不变。先对共用
时标的系数求差再取绝对值，能保留压缩前后的相消。三档半径下
压缩差均满足预算，绝对温升相对标称的变化仍多项未决。以上仅限
合成 x 向双脉冲 Q，不改变 P 的历史超差或 9 点训练失败。
