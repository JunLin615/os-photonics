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

## Vector near field / 矢量近场

```python
from os_photonics.utilities import guide
from os_photonics.finite_aperture import solve
case = guide("finite_aperture")["example"]
plane = case["plane"]
plane.update(ex=plane.pop("field"), ey=[[[0,1]]], field_unit_v_m=2)
r = solve(**case)
print(r["plane"]["ex"], r["ez_V_m"], r["H_A_m"]["y"], r["flux_z_W_m2"])
```

For a nonmagnetic transparent half space, prescribe peak tangential
electric fields ex, ey with a common positive conversion factor to V/m.
Zero tangential field is imposed outside the input rectangle. The integral
of each boundary component against G = exp(ikr)/(2πr) gives U and V.
Use E = (−∂z U, −∂z V, ∂x U + ∂y V) and H = curl E / (i k Z) with
Z = 376.730313/n Ω. Derivatives act on observation coordinates and
are evaluated analytically before quadrature. The output plane stores
peak transverse V/m at unit scale. Additional arrays report longitudinal
V/m, xyz A/m and signed local Re(E × H*)z / 2 in W/m². Point values
give no integrated power. The prescribed boundary does not solve for
the fields induced on a physical stop. Refine subcells especially near
edges and for small gaps. See tests/vector_aperture.py for disk checks.

透明非磁半空间可给定切向电场 ex、ey 和共同峰值电场标度。矩形外切向电场
取零。以格林函数 G 分别积分两个分量得 U 和 V，按上式对观测坐标解析微分
后求积。输出面切向电场采用单位标度，另给纵向电场、三分量磁场和有符号
正向局部时间平均能流密度。点值不代表积分功率，给定边界不自洽求解真实
光阑的感应场。小间距及边缘应细分网格。圆孔核对见上述测试。

## Integrated detector watts / 像元积分功率

```python
# With the vector input above / 沿用上面的矢量输入
sensor = dict(shape=[1,2], center_nm=[0,0], pitch_nm=[400,400],
              active_nm=[360,380], samples_per_axis=2)
d = solve(**case, detector=sensor)["detector"]
print(d["pixel_W"], d["active_W"], d["active_change_W"])
```

The optional detector evaluates the vector integral directly at new
quadrature points on the observation plane, even outside the saved grid.
Use world [x,y] for the array center and [rows,columns] for shape.
Active rectangles default to pitch. Report signed net watts per pixel and
over all active areas, using 2m midpoint samples per axis for m supplied.
Changes are fine minus coarse (m) with source subcells fixed. These
differences do not bound errors. Vary source and sensor sampling separately.
No detector backaction, quantum efficiency or clipping of negative flux.

可选探测器在观察面独立布点重新计算矢量积分，可超出保存的取样网格。
阵列中心采用世界坐标 [x,y]，形状按行列，有效矩形默认全填充。报告逐像元
和全部有效面积上的有符号净瓦数。输入每轴 m 点，返回每轴 2m 点的中点积分
及其与 m 点结果的差。差值不代表误差界，源面与探测面应分别加密。未考虑
探测器反作用、量子效率或负通量截断。
