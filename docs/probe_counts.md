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
