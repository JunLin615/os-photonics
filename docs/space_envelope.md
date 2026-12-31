# Finite pulses on a moving film / 动膜有限包络

Use NumPy and SciPy with the installed package. Edit the synthetic JSON or call
`os_photonics.space_envelope.solve(**job)`. Compare the impulse and cavity models
in [space_spectrum](space_coated.md).

安装后需要 NumPy、SciPy。修改合成输入即可重算。多膜冲激与热回馈另见上方链接。

~~~sh
python -I -m os_photonics.space_envelope --example > pulses.json
python -I -m os_photonics.space_envelope < pulses.json
python -I tests/space_envelope.py
~~~

## Reference planes / 参考面

Launch along +z from vacuum at z=0. Each pulse supplies a centered [y,x,xy,real/imag]
field `xy_sqrt_W` normalized to square root watts per projected cell, and a dimensionless
complex `envelope` at increasing `time_s` knots. Use zero endpoints, linear interpolation
and zero outside. All pulses share the same exp(−iωt) reference and add coherently.
The reflection returns to z=0 and transmission reaches `sensor_z_nm`, both in fixed
laboratory xy. Gates in seconds may overlap. Each image gives total and gated joules
per cell. With `fields=true`, linearly interpolate `baseband_xy_sqrt_W` over the reported
times, then multiply by exp(i × phase_rate_rad_s × t) to obtain the complex envelope.

真空中从零面向 +z 入射。网格以原点居中，间距 pitch_nm，复数为实虚对。
各脉冲共用 exp(−iωt)，逐格 xy 场以 √W 归一，乘以两端为零、区间外为零的
无量纲复折线，再相干求和。反射回到零面，透射到 sensor_z_nm，均用固定 xy。
gates_s 可重叠，输出整窗与分门逐格焦耳。需要复场时设 fields 为真，先线性插值
基带，再乘 exp(i × phase_rate_rad_s × t)。

## Clock and energy / 时钟与能量

Use a single space_spectrum face with one wavelength row of optical constants,
optional registered sag and temperature, no feedback. The local s and p responses
use the axial incident direction and local normal. Put d = initial local depth,
β = velocity_m_s / c, a = (1+β)/(1−β), D = local common reflection/transmission
delay of that polarization. A launch at u hits at (u+d/c)/(1−β) and exits D later.
Return time is au+(1+a)d/c+(1+β)D, through time u+sensor_z/c+(1−β)D. Vacuum carrier
phase uses the actual two flight distances. The film coefficient already contains
the carrier phase inside the stack. Reflected field scales by 1/a including time
dilation, giving reflected energy fraction R/a. Heat fraction is (1−β)A, work
fraction β(1+R/a−T) on the unmasked incident energy. Clipped energy is separate.
The integration cuts at all shifted knots and gate boundaries. Squared modulus
is quadratic between cuts after the common phase cancels.

单膜沿轴匀速，表内仅一行光学常数，可给登记的静态温度与面形。各格按局部法向和
轴向入射求 s、p 响应。上式 d 为初始局部深度，D 为对应偏振反透共用的时延。
仅真空段另计载波相位。回程伸缩后反射能量比 R/a，吸热比 (1−β)A，机械功比
β(1+R/a−T)，遮挡单列。按所有到达折点和门边切分，公共移频相消后逐段精确积分二次功率。

## Limits and checks / 适用范围与复核

Narrowband, shallow slope, slow translation. Periodic Fresnel diffraction uses nominal
plane separations at the carrier. Local height changes flight time and phase, while
angular group delay and height-dependent changes to diffraction are omitted. Check
pitch, padding, bandwidth and travel against the study before using the result.
The number of transforms grows with distinct arrival times. The energy residual
tests accounting only. No multi-film feedback, strain work or measured validation.

限窄带、浅坡、低速。按名义面间距在载频做周期菲涅耳衍射，局部高度只修正飞行时刻和
相位，忽略角向群时延与衍射距离变化。应另核步距、扩窗、带宽和位移。不同到达时刻越多，
变换次数越多。残差仅核收支。未接多膜回馈、应变功或实测。合成测试用独立有限门三角脉冲
互相关、四分之一波膜、完整相消和高斯束正负斜面走离 2 × 斜率 × 名义距离核对。
