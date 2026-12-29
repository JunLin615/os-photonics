# Triangular phase screen / 三角相位面

Use solve({"task":"examples"})["phaseface"] as a starting input. Supply
source, positive vacuum wavelength_nm, receiver_uv as in [pupilheat](pupilheat.md)
(CCW nonoverlapping triangles on the unit square, 128 faces maximum),
one signed **unwrapped** opd_nm per vertex (up to 10000 wavelengths)
and up to 1024 distinct integer orders [m,n], each index within ±10000.
The origin is the lower left in the supplied u,v chart. No axis flip.
With time factor exp(−iωt), increased optical path gives positive phase.
Convert signed normal displacement to OPD before submission, including any
reflection factor and propagation geometry.

For uniform scalar illumination with full-square power one, amplitude
[real,imag] is the integral over covered area of

    exp(2πi [OPD(u,v)/λ − m u − n v]) du dv.

Interpolate path linearly over each face. The exponential average is twice
the difference of two adjacent segment averages divided by i times the
largest phase span. Near coincidence (span ≤0.25 rad) integrate the
Taylor series through degree 14 about the middle vertex. Independent tests
use separable sinc integrals including a ramp exactly matching a receiver.

power is squared modulus for zero field outside coverage. Parseval gives
covered_area as total over all integer modes. unselected_power is the
remaining power after listed modes, subject to roundoff. If missing field
has modulus at most one, any completion changes each amplitude by at most
the missing area. full_power_interval applies this bound separately.
These scalar orthogonal projections do not model vector diffraction,
propagating-order cutoffs, or flux at any physical port.

合成样例中心光程为半波，其余四角为零。均匀照明下归一光程
t 的密度为 2(1−t)，0≤t≤1。零级复振幅为 4/π²+i 2/π，功率约
0.56954。只保留平均光程会把该功率高估到 1。

双包运行 examples/area_heat.py 可把热网络温升线性映射到另一块
归一化相位面。规定每 K 增加 200 nm 光程，沿用相同的 u,v 节点，
独立探测光均匀照明，波长 633 nm。零级约 0.68749。这个比例来自
规定映射，未求真实材料系数、相位面变形或亚波长传输。
