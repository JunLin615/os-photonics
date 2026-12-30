# Passive port calibration / 被动端口标定

Run the installed example in a Python environment with no optional packages.

```sh
python -m os_photonics --python-example probe_counts | python -m os_photonics.probe_counts
```

Use vacuum wavelength in nm and a full-azimuth polar band in degrees.
The two rows per degree give S1 then S2, in increasing degree from
zero. Use unit orthonormal local Legendre probes in direction cosine,
with both components following the x-polarized sphere convention in
[continuous annular reception](vector_shell.md). All probes refer to
the same stationary receiver and phase origin. Specify source and kind
(synthetic or measured), and retain the full input with the result.

Each row is [plus at phase 0, minus at 0, plus at π/2, minus at π/2].
For complex response z the mean of a balanced output is
D + photons |z ± exp(i phase)|²/2. Both inputs use the same known
effective detected photon number per phase before receiver losses.
D must be equal within a pair. Only unsaturated linear detectors with
Poisson counts are covered. Give raw integer counts through 10¹⁵ and
a bound on each independent phase deviation in radians.

The returned center [real, imaginary] estimates **conjugate(z)**.
Use the radii with the centers as simultaneous confidence disks.
Alpha is a fixed-design failure probability allocated over both tails
of every count. An incompatible result means the inferred disks exclude
a passive port, conditional on this count model. An outer bound alone
does not establish that a single physical receiver reproduces every
observation. The spare norm limits unsampled modes. Calculations use
floating point. No systematic gain error or input calibration error is
included.

每阶两行按 S1、S2 排列，每行是两相的正负端口原始计数。示例第一行
响应约为 0.3+0.4i，返回接收系数约为 0.3−0.4i。需独立确认参考功率、
相位原点、等暗均值、线性无饱和及正交归一。结果只适用于记录的
波长和角带，未知模式仅受被动性约束。失覆盖概率按一组预定曝光分配。

## Synchronous reference / 同步参考

To remove a separate rotation on each probe, use the same command
with phase_error_rad set to zero and supply monitor. For example,
modify the installed synthetic example in Python.

```python
from os_photonics.probe_counts import calibrate
from os_photonics.utilities import guide
case = guide("probe_counts")["example"]
case.update(phase_error_rad=0, monitor=dict(
    photons=10**6, differential_rad=.0001,
    unit=True, synchronous=True, paired_rotation=True,
    counts=[[1000010, 1000010, 2000010, 10]]*2))
print(calibrate(**case))
```

Both arrays use the same row order and detector assumptions. For each
row the pilot response must be unity before rotation. Both quadratures
share one rotation within each arm. Bound the difference between arms
with differential_rad. The monitor consumes half of alpha. A disk
excluding unit magnitude returns incompatible. One containing zero
can leave the phase unresolved. For a successful outer bound inspect
pilot_intervals and pilot_half_rad in each row. Keep raw arrays and
independent evidence of synchronization. The example corrects the
first coefficient to approximately 0.4+0.3i.

每行导频与信号同步采集，各自的两相曝光共享旋转。臂间差模上限由调用者
提供。导频计数无法自动证明该上限或排除探针失配。安装后用
`python benchmarks/pilot_phase.py | python -I benchmarks/pilot_replay.py`
可重放合成计数。

### Bounded clock lag / 有界时差

For nonsimultaneous arms replace the two synchronization flags in
monitor with one timing object. Keep unit=True, phase_error_rad=0,
the differential bound and both raw count arrays.

```python
case["monitor"].pop("synchronous")
case["monitor"].pop("paired_rotation")
case["monitor"]["timing"] = dict(signal_half_s=5e-6, pilot_half_s=5e-6,
                                midpoint_lag_s=10e-6, max_rate_rad_s=2.)
print(calibrate(**case))
```

In each row assume stationary port coefficients and a shared phase
function with absolute rate bounded by max_rate_rad_s. Within each
arm both balanced quadratures must lie inside its declared half span
about its own midpoint. Each pair retains common dark means, matched
powers and simultaneous plus and minus readings. Multiply each half
span by the rate for the coordinate error passed to infer. The angle
between midpoint rotations is bounded by rate times the maximum
absolute midpoint lag plus differential_rad. The latter bounds a
constant arm offset within a row. Keep independent timing and phase
calibration records. Counts alone do not supply these bounds.

Run `python benchmarks/pilot_timing.py` (512 JSON lines with raw counts).
The [synthetic stress test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231044087)
covers both injected coefficients in 256/256 timed trials. Assuming
synchrony covers 96/256, misses 112 and rejects 48. With half spans
5 μs and lag 10 μs, the 10¹⁴ photon synchronous control misses 32/32.
The timed maximum radius there is 2.985e−5. These draws do not establish
a coverage probability.

两臂分别给出读出相对本臂中点的最大时间差、两中点最大时差和公共相位
速率上限。每行另允许固定差模偏置。合成试验中，计入时差的全部 256
次均覆盖，误作同步时 112 次漏界、48 次不相容。真实时钟、相位相关、
标定与探测器饱和仍需独立依据。
