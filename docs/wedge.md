# Finite beams on a wedge / 楔形基底有限光斑

Install with NumPy and Node. Run the synthetic two-line experiment or pass the
same keywords to `os_photonics.wedge.solve`.

```sh
python -m os_photonics --python-example wedge | python -m os_photonics.wedge
python -I tests/wedge.py
```

The front is z=0, the rear z=d+x tan α with d=substrate_thickness_nm and
α=wedge_deg. Use [film](film.md) layers from incident medium to substrate,
back_layers from substrate to exit. Coatings can absorb and disperse.
Use positive constant real incident_n, substrate_n, exit_n. Slits measure
signed outward normal Poynting flux over increasing intervals in nm.
slit_R_nm runs along x from (0,0), slit_T_nm along (cos α,sin α) from
(0,d) in the x,z plane. Both integrate over y. Missing power includes
uncollected light and cannot determine absorption.

Beams add incoherently in W. Each has wavelength_nm in vacuum, polarization
s or p, angle_deg toward +x from +z, power_W and surface waist_nm w.
The incident unit-flux spectrum is proportional to exp(−u²/4−iu x_nm/w),
u=w(kx−kx₀), with optional displacement x_nm (default zero).
Use exp(−iωt). For every coherence μ in [0,1] apply the same random
round-trip phase to all directions within a beam as in [backside](backside.md).
Orders i,j interfere with weight μ^|i−j|. μ=0 still preserves diffraction
within each order. by_beam follows input order.

An internal angle b at the front becomes b+α at the rear and b+2α
on return to the front. Propagation of the spectrum between reference
origins adds kz d per leg using the positive axial magnitude. Recompute
each film at its own angle with tangential E and normal flux normalization.
The transverse wave number Jacobian from initial glass angle b₀ to angle v
at a face is cos(v)/cos(b₀). Multiply the integrated spectral amplitude by
its square root. Sum all E,H pairs with the analytic slit sinc kernel.

Use even samples 16–512 (default 64) over −8<u<8. Include orders 0 through
returns (1–32, default 6) in each port, where order zero is prompt reflection
or first transmission. Compare half sampling and deleting the last order
separately. grid_change_W and order_change_W sum absolute beam changes
in R,T order. sampled requires their sum per port ≤ atol_W. Otherwise
inspect unresolved. These differences cannot bound aliasing or later echoes.
Require propagating sampled paths at both faces. Keep the entire beam far
from the apex, edges and grazing incidence. The geometric ±4w footprint
and slit checks cannot exclude diffraction at a physical edge. This is a
sequence of infinite-plane interactions without a model of the apex.

安装后按上例运行。前表面为 z=0，后表面沿 x 增厚时楔角取正。
反射狭缝以正面原点为零，透射狭缝从 (0,d) 沿斜面量距。每束光在
前表面给出高斯半径、偏移、真空波长、偏振、角度和瓦数。
光束间非相干，每束各角谱分量共享同一往返随机相位。每程重算角度、
膜系复振幅、相位和投影。各狭缝读数为朝外有符号能流，未接收部分
不能归为热量。对 R、T 分别逐束累加网格变化和截去末项的绝对变化，
总变化超限保留未决。此项检查不保证连续角谱精度或剩余回波上界。
限透明基底、传播端口、远离楔尖及边缘的二维入射，忽略边缘散射。

合成 532 nm s、660 nm p 各 0.5 mW，12° 入射，基底厚 60 µm、
楔角 0.08°，表面半径 30 µm。μ 为 0、0.5、1 时透射读数约
838.940、860.474、882.199 µW。测试以实验室坐标直接积分真空斜面
与一次楔面回返 E、H，另用平行板无限回波角谱对照双面有损镀膜。
没有实测或仪器标定。
