# Registered complex relay / 跨网格复场传递

```python
from os_photonics.utilities import guide
from os_photonics.field_relay import solve
case = guide("field_relay")["example"]
r = solve(**case)
print(r["coverage"], r["input"]["forward_W"])
print(r["output"]["diagnostics"]["incident"]["forward_W"])
print(r["output"]["ex"][0][0])
```

Use Python or send JSON on stdin to `python -m os_photonics.field_relay`.
Supply a [screens](screens.md) input without task or steps as plane, using
the same +z direction, exp(−iωt), medium and fixed lab axes on both sides.
Each origin is the world [x,y] in nm of sample [0][0]. shape is [rows,columns].
The image at (X,Y) uses object coordinates (X/M,Y/M), with signed
magnification M and uniform phase_rad added between conjugate planes.
The example doubles a synthetic oblique p wave and halves the sample spacing
relative to the image. request contains the new complex samples and is
directly replayable with the kernel. output continues through steps on
the target grid, with detector coordinates relative to target_origin_nm
and z measured from the image.

We evaluate the discrete Fourier series, dropping frequencies outside
[−0.5,0.5) cycles per target sample. For |M| ≠ 1 also discard grazing
and evanescent orders on either side (squared direction cosine ≤ 1e−14).
rejected_transverse_mean_square uses the input amplitude units squared.
The ideal relay divides amplitudes by |M| and multiplies s and scalar by
√(cos θin / cos θout), tangential p by its reciprocal. This preserves
retained forward flux for a complete magnified period. Use field_unit_v_m
for absolute vector watts. Check diagnostics for sampling. Cropping changes
power and periodizing a nonmatching window can introduce edge diffraction.
No physical lens aberration, stop or inferred phase.

coverage measures the fraction of the target rectangle inside the image
of one input period, extending cells by half a pitch. Incomplete windows
return null fields unless periodic_extension=true explicitly permits
replicas. Propagation after imaging always repeats the new grid.

输入 plane 沿用 screens 格式，去掉 task 和 steps。两侧为同一透明介质、
固定实验室坐标、正 z 传播、时间因子 exp(−iωt)。两个原点分别为首样点的
世界坐标 [x,y]（nm），shape 为行列数。像点 (X,Y) 对应物点 (X/M,Y/M)，
倍率可带符号，另加共轭面间相位 phase_rad。示例将合成斜入射 p 波放大两倍，
像面采样加密一倍。request 可直接复算，output 按目标网格继续执行薄屏和传播。
探测器坐标相对目标首样点，轴向距离从像面算起。

按离散傅里叶级数求值，剔除目标每采样点 [−0.5,0.5) 周期以外的频率。
倍率绝对值不等于一时还剔除任一侧的倏逝与掠射分量（方向余弦平方 ≤ 1e−14）。
报告输入横向振幅均方剔除量。振幅除以倍率绝对值，再按上式修正 s、标量和
切向 p，使完整像周期的保留阶次正向通量守恒。矢量场提供峰值电场标度可得瓦数。
未模拟镜头像差、光阑，也不从强度推断相位。

覆盖率是目标矩形落在单周期像内的面积比例，边缘外延半格。覆盖不全时场为空，
除非明确允许周期延拓。裁切改变功率，后续传播周期重复新窗口，边界不匹配会
引入衍射。请检查采样和窗口依赖。

## Registered CSV restart / 带原点的 CSV 续算

Set image_z_nm to the image reference plane coordinate (default 0).
This labels the output without adding optical path. Archive the utility
with `archive.write`, then use
`python -I -S examples/read_field.py run.zip beam --step 0` for a saved
plane or omit --step for the final one. Both field_relay and field_csv
records export world coordinates. To [resume](screens.md) use field_csv
with origin_nm equal to the exported first sample, exp(-iwt), the actual
exit index, shape and pitches. CSV does not encode the medium. In particular
check exit_n after a stack. Local detector coordinates remain unchanged.
See tests/registered_field.py for a complete synthetic round trip.

image_z_nm 为像面坐标，默认零，只做定位，不附加光程。两种工具均可从归档按
上列命令导出带世界坐标的复场，省略步号取末面。用 field_csv 续算时提供导出首点
origin_nm、负时间约定、形状、节距和实际出口折射率。CSV 不含介质，经过均匀膜
需核对出口介质。探测器仍按局部坐标放置。完整合成往返见测试。

## Coherent combination / 相干合束

```python
from os_photonics.field_coupler import solve
from os_photonics.utilities import guide
case = guide("field_coupler")["example"]
r = solve(**case)
print([p["power_W"]/r["image_W"] for p in r["ports"]], r["balance_W"])
```

Supply two phase-locked arms at a common wavelength and host, already
expressed in the same unfolded forward basis. Each requires its own
field_unit_v_m and phase_rad relative to a shared reference. After relay,
apply the symmetric unitary matrix with diagonal √(1−cross_fraction)
and off-diagonal i√cross_fraction, default half power. Both output ports
propagate independently through identical steps. Each power_W is measured
before steps. balance_W subtracts total registered input watts from summed
output port watts at the coupler. Missing windows leave both ports null.
The synthetic quadrature example sends all power to the second port.
No inferred reflection parity, optical delay, partial coherence or
polarization-dependent splitting. See screen_power for incoherent modes.

两臂须锁相、同波长、同宿主，已转换到共同展开的前向偏振基，各给峰值电场
标度和对共同参考的附加相位。配准后施加对称幺正矩阵，对角为直通功率比
平方根，非对角为交叉功率比平方根乘 i，默认等分。两出口分别执行相同步骤。
功率和闭合差均取耦合器处。窗口不全时两出口均为空。合成正交相位例全部
功率进入第二端。未推断反射坐标翻转和光程，未模拟部分相干或偏振相关分光。
非相干模式请用 screen_power。

## Standalone restart request / 独立导出续算请求

```sh
python -I -S examples/read_field.py arms.zip pair --port 1 --step 0 --restart | python -m os_photonics.field_csv
```

For field_coupler specify port 0 or 1. Without --restart the reader emits
CSV as before. With --restart it prepares a simulated field_csv request
for any supported record, retaining grid, coordinates, exit medium, record
digest and peak calibration where available. Replace the zero gap with
new steps. An exactly dark vector input to a screens stack has zero watts
and undefined (null) fractions. Uniform relay fields use the exact DC
coefficient to prevent spurious high orders during cancellation.

耦合器归档须选择端口 0 或 1。省略 --restart 时仍输出 CSV。加此选项可对支持
的记录生成 field_csv 模拟续算请求，保留网格、坐标、出口介质、记录摘要和已有
峰值标度。将零间距换成新步骤即可。全暗矢量场通过 screens 均匀膜时瓦数为零，
比值未定义，返回 null。均匀场传递直接取直流系数，避免相消时引入虚假高阶。
