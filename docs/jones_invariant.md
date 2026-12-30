# Complementary gate invariant / 互补曝光不变量

Use `os_photonics.jones_invariant.screen(channels=channels,
plateau_weight=.75, weight_radius=1/64, weight_pilot=[.757, .001])`
with [jones_affine](jones_affine.md) channel records. The pilot is
optional. Each channel needs one reading per gate, labels 0 and 1.
Only the Python standard library is required.

Write the two instantaneous responses as M+f and M+g, with
f=A cos φ+B sin φ and g=−A sin φ+B cos φ. Their weighted readings
y and z satisfy

    (y−z)² = (2w−1)² [2(A²+B²)−(y+z−2M)²].

This follows by adding and subtracting the complementary mixtures.
Intersect opposite calibration sums to bound 2M, and difference
opposite readings to bound 2A and 2B. Bound each square separately,
keeping zero when the input crosses zero. Divide only by strictly
positive endpoints of the nonnegative bracket. This retains equal
weights and constant signals. Intersect the resulting outer intervals
for (2w−1)² across channels and with the specified timing limits.
The arithmetic uses exact fractions of the input numbers.

An empty intersection excludes the common model. Otherwise the
result is unresolved with a necessary squared_imbalance interval as
fraction strings. This test discards the phase, sign of the imbalance,
and some calibration correlations. Use the full solver for witnesses.

互补曝光读数的差平方满足上式，用相对的两项标定值之和约束两倍
均值，用差约束两倍谐波系数。区间跨零时平方下界取零，仅在端点
严格为正时作除数。各通道与导频的必要区间取交集，空交集可排除，
否则仍未决。相位、占比偏离一半的方向和部分标定相依信息已丢失。

For the [registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234341432),
generate weights.jsonl as in the linked guide and use the checkout
including the threshold script from #1628.

```sh
python -I tests/jones_invariant.py
python -I benchmarks/jones_pilot_bias.py <weights.jsonl >bias.jsonl
python benchmarks/jones_pilot_threshold.py <weights.jsonl >threshold.jsonl
cat bias.jsonl threshold.jsonl | python -I benchmarks/jones_invariant.py
```

None of 94 known witnesses was excluded. The necessary test excluded
16/16 opposite biases at each of the three smallest pilot radii,
5/16 at each of 1/128 and 1/64, and 3/7 at the threshold lower ends.
It excluded zero of 80 swaps. All are synthetic hard-error checks.

已知 94 个共同见证无误排。最小三档各排除 16 个反偏，较宽两档各
排除 5 个，临界下端排除 3/7，80 个交换均未决。仅限合成硬误差。

## Cross-channel phase / 共同相位

Use `cross_screen` with the same arguments to add a pairwise necessary
test. With X=2A, V=2B, S=(2w−1)(y+z−2M), D=y−z, define

    U = ((X+V)S + (X−V)D, (X+V)D − (X−V)S)
    H = X²+V².

Then U = H(2w−1)(cos φ, sin φ). For every pair of channels i and j,
each component of Uᵢ Hⱼ − Uⱼ Hᵢ must contain zero. The test uses no
division by contrast or gate imbalance. It can lose discrimination
near equal weights or constant signals. On a conflict the returned
indices and coordinate use zero-based order (cosine then sine).

Run `python benchmarks/jones_cross.py <invariant.jsonl` with the
output from the preceding study. This [comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234387744)
excludes all 80 swaps while retaining the 94 witnesses as unresolved.
Counts on opposite biases and threshold lower ends stay unchanged.

cross_screen 增加相位向量的逐对一致性判据。两通道的向量与对方
的谐波幅度平方交叉相乘，差的任一分量排零即可判冲突。相等曝光
或常量信号不需作除数，但可能丧失判别力。80 个交换均排除，
94 个已知见证均保留为未决，反偏与临界下界计数未变。

## Joint report / 联合报告

```sh
python -m os_photonics --python-example jones_invariant | python -m os_photonics.jones_invariant
```

Call `os_photonics.jones_invariant.solve(**request)` with the same JSON
fields. Supply source, channels, plateau_weight, weight_radius and
depth. Use [jones_affine](jones_affine.md) timing pilot and search
limits. The report includes squared and shared necessary tests and
the original phase and duty search. Incompatible requires a necessary
test to fail or the search to exclude all boxes. Compatible requires
an actual search witness. In the installed synthetic case the phase
can be zero with weight 3/4. Reversing only the second channel's gate
readings yields a conflict. Interpret the data as hard intervals for
two constant-amplitude inputs separated between plateaus by a quarter
period. Include calibration, model and readout uncertainties yourself.

For the [joint comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234431392)
run `python -I benchmarks/jones_gate_report.py <cross.jsonl`, using
the previous comparison's output. This rechecks the worst-case design
question. Use the original pilot radius for actual observations.

安装入口返回两种必要条件以及完整相位和占比搜索。必要条件冲突
或搜索全部判空才排除，必须有实际见证才判相容。安装示例允许
零相位和 3/4 占比，单独反转第二通道两帧后产生冲突。模型假设两束
幅度固定，平台间相移为四分之一周期。需自行计入标定、模型和读数误差。
