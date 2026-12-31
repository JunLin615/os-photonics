# Isolated scalar aperture / 孤立标量孔径

```python
from os_photonics.utilities import guide
from os_photonics.finite_aperture import solve
case = guide("finite_aperture")["example"]
r = solve(**case)
print(r["plane"]["field"], r["diagnostics"])
again = solve(**dict(case, plane=r["plane"], origin_nm=r["origin_nm"],
                     input_z_nm=r["output_z_nm"]))
```

Use JSON stdin with `python -m os_photonics.finite_aperture`. The example
samples a synthetic square aperture on a wider grid. Each input [real,imag]
value in [row][column] gives a constant complex scalar Dirichlet boundary
over one whole cell. Outside the aperture grid the field is zero. The
origins are [x,y] at the first sample centers. shape is [rows,columns].
Use vacuum wavelength, real positive n, exp(−iωt) and nm throughout.
At distance z=gap_nm>0 integrate over source area with the outgoing kernel

    z exp(i k r) (1 − i k r) / (2 π r³),    k = 2 π n / wavelength_nm.

Here r is the full 3D distance. The result retains absolute propagation
phase and input amplitude units. No power renormalization, periodic
replicas, vector boundary conditions or prediction of watts. Reusing
the sampled plane assumes a new finite stop and piecewise constant field.
Use [field_relay](field_relay.md) for a periodic continuation instead.

Increase midpoint subdivisions per axis (subcells) at fixed source pixels
and compare complex fields. Diagnostics bound phase variation by k times
the subcell diagonal and compare that diagonal to z. Resolve both before
drawing conclusions. Separately refine the aperture geometry. Direct work
scales as nonzero_subcells times target samples. See tests/finite_aperture.py
for an independent circular aperture axial check.

合成例将方孔衍射场取样到更大窗口。每个 [行][列] 的复数对指定整格恒定的
标量边界场，窗口外为零。两端原点是首格中心 [x,y]，形状为行列数，采用真空
波长、正实折射率、负时间约定，长度单位 nm。按上式沿正 z 对源面积积分，
r 为三维距离。保留绝对传播相位和原振幅单位，不作功率重归一，无周期副本，
未求解矢量边界或绝对瓦数。再次用作输入相当于重新截光并假定格内场恒定。

固定像素增加每轴中点细分数，比较复场。诊断给出子格相位跨度上界及对角线与
传播距离之比，另需独立加密孔径几何。计算量正比于非零子格数乘目标点数。
圆孔轴上解析对照见测试。
