# Probe a loaded optical surface / 联合载荷下的反射面

Use [film_loads](film_loads.md) or a replayed film_window sample's
loads. Install [OS Physics c02eef56](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)
alongside Photonics. Run `python examples/film_probe.py` from this
checkout for the mesh builder, input units and independent controls.

```python
from os_photonics.film_probe import film_probe
from os_photonics.film_loads import film_loads
from examples.film_probe import fixture  # from checkout, see script
patches, model = fixture(2)
report = film_probe(film_loads(source="synthetic", patches=patches), **model)
print(report["wavefront"]["joint"]["plane_removed"]["rms_m"])
```

Use one bench frame in metres. Supply an unloaded linear tetrahedral
structure with fixed zero displacement constraints, constant elastic
and expansion properties. Give exterior receiving triangles, projection
tolerance_m and max_angle_deg for outward normals. Use thermal
conductivity_W_mK by material and a common stress-free and bath
reference_K at bath_nodes. All other faces are insulated outside the
applied heating. Both transfers must select the same unique triangle
for every patch. Avoid shared-edge hits. Compare projection distances,
covered centroid and moment shifts, balance_W, residual_W and residual_N
against the relevant scales. Supply both blocks from the same exposure.
Matching point and source labels alone cannot prove this.

The joint assembly includes the mapped nodal forces and thermally
induced strain. Two static controls use the same temperature without
applied force, and the same force without heating. Supply observe
indices on one xy plane, positive quadrature area_m2 in matching order
and vacuum wavelength_nm for an independent weak normal probe along
+z. [Wavefront](wavefront.md) uses twice the physical z displacement,
without adding pose. Inspect opd_closure_m for the largest absolute
difference between joint OPD and the sum of both controls. After
removing the fitted plane, the joint mean square equals the sum of
the two control mean squares **plus** plane_removed_cross_m2, twice
their weighted residual product. Coherent intensities are nonlinear.

## Four synthetic tiles / 四块合成支承

Separate cubes of side L=100 µm have perfectly guided x and y
displacements (both zero throughout), zero Poisson ratio, E=1 MPa,
α=1.5×10⁻⁸/K and k=100 W/(m K). Fix the rear z=L at 300 K and zero
axial displacement. Each front tile receives 0.75 or 0.25 W, alternating
on the two diagonals. A 532 nm normally incident pump sees a synthetic
2 µm layer of index 1+2i. Transmission is negligible. Use the opaque
interface R=1/2 as a control. For incident P the heat Q=P/2 and
force F=1.5P/c along +z are uniform over A=L². One centroid per
triangle integrates the constant flux and traction against linear
shape functions exactly.

The temperature rise Q(L−z)/(k A) is linear. With tensile stress
−F/A, integrate the axial strain α ΔT−F/(A E) from the fixed rear
to the front. The double-pass optical path change is

    OPD = 2 F L/(A E) − α Q L²/(k A)

The area mean also holds for the linear tetrahedral approximation.
Use the virtual displacement 1−z/L in the axial direction. The strain
test integrates the axial displacement gradient to the difference
of the two face integrals, and integrates the linear temperature
exactly. Individual front nodes need not reproduce the exact solution.

| OPD in pm / 光程差 | heat / 热 | force / 力 | joint / 联合 |
|---|---:|---:|---:|
| Bright minus dim tile mean / 亮暗均值差 | −37.500 | +50.035 | +12.535 |
| Continuum plane-removed RMS / 连续去平面均方根 | 18.750 | 25.017 | 6.267 |
| Sampled RMS, 4 divisions / 四等分节点均方根 | 18.766 | 25.017 | 6.316 |

For equal tiles the continuum checkerboard has zero fitted tilt.
The joint sampled RMS for 1, 2 and 4 divisions per axis is 11.087,
6.900 and 6.316 pm. Both displacement and optical sampling change.
The area means agree on all three grids while local shape errors
remain. The script also rejects reversed normals and mismatched sources.

This is a synthetic one-way sensitivity study. The ideal support
receives integrated loads and has no optical effect. Film depth, film
stiffness, support optics, differential reflection phase, temperature
feedback, probe loading, edge diffraction and instrument noise are
omitted. The picometre differences are predictions of the model.
No resolution of a real instrument is assumed.

用同一次照明的点热源和点力，按外法向在相同三角面上唯一投影。
指定右手 bench 坐标、线性四面体、零位移约束、各材料导热率和恒温
节点。参考温度等于热浴温度。另用独立弱探针沿 +z 法向入射，以
同一组平面节点及面积权重计算双程光程差。联合热弹性解与仅温升、
仅外力两组对照分别求解。检查投影距离、质心和力矩变化、热平衡及
自由度残差。去平面后的均方值需要保留两组残差的交叉项，不能直接
相加两组均方值或光强。

四块立方体的横向位移处处为零，背面恒温并固定轴向位移，前表面
均匀受热受压。每个三角形取一个质心样本。由线性温升场和轴向应变
得到上式，取 1−z/L 为虚位移可知面积均值对线性单元也成立。
单独计算热膨胀会把亮暗光程差方向算反，漏算热膨胀则高估约四倍。
三档网格联合均方根分别为 11.087、6.900、6.316 pm。面积均值正确
仍会有局部面形偏差。位移网格和光学采样同时改变。

仅限合成单向联算。支承在光学上假定不可见，忽略膜厚力臂、膜刚度、
差分反射相位、温度反馈、探针载荷、边缘衍射及仪器噪声。数值不代表
真实仪器分辨率或实测结果。
