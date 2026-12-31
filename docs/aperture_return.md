# Coherent returns / 多面相干反射

Run the installed aperture_return example with
`python -I -m os_photonics --python-example aperture_return | python -I -m os_photonics.aperture_return`.
Use a calibrated monochromatic vector input in the conventions of
[aperture_path](finite_aperture.md). Each ordered screen uses a step grid
and constant complex [real,imag] r,t for both sides and both local
tangential components. Each hop uses the target's subcells. The whole
target must lie in the emitting half space on every hop. Only adjacent
screens exchange light. The drive is fixed and the exit has no incident
field. For incident fields F from the front and B from behind, emit
t F + r B forward and r F + t B backward, with phase referenced to each
sheet and time exp(−iωt). Use physically appropriate coefficients.

The forward sweep uses the preceding backward fields, initially zero.
The backward sweep uses the latest forward fields. Stop on maximum
absolute component change in backward incidence (peak V/m), or report
unresolved after max_sweeps. Both output boundaries may feed aperture_path
as plane and frame. For reflected emission v reverses, row order reverses
and the v component changes sign. Keep the entire returned frame.
Inspect residuals and vary grids and subcells. Iteration convergence
does not establish field accuracy or passivity. Local prescribed screens
omit edge currents, angular dependence and nonlocal material coupling.
These finite windows do not supply a closed power budget.

输入为单色峰值矢量场。每面给局部切向场双向共用复反透系数，邻面必须
整体位于相应发射半空间。前扫与后扫交替，反向入射场分量最大变化按
V/m 判定，超限保留未决。反射场翻转行序、v 轴和对应分量，续算须带
完整坐标系。仅为局部指定屏，忽略边缘电流、方向依赖和非局域耦合，
不保证全空间功率守恒。tests/aperture_return.py 对照离散双面几何级数
与倾斜透明极限。

## Two-sided polarization / 双向偏振

A screen may replace r and t with one jones object. Supply four
aperture_path Jones grids named t_front, r_back, r_front and t_back.
Each is [row,column,output component,input component,real or imaginary].
Use the original u,v axes for every block, including back incidence.
Outgoing forward field equals t_front F + r_back B. The other side
receives r_front F + t_back B. The reverse chart conversion follows
this sum. Tests include cross-polarized transmission and unequal
reflection from opposite sides. The test checks algebra only. Provide
your own frequency-specific physically consistent data.

可逐面改用 jones 对象，四组矩阵分别描述两侧入射的透射与反射。
所有矩阵均用原面 u,v 基，按行、列、输出分量、输入分量、实虚排列。
反向场在相加后才换坐标。交叉偏振和正反不同反射的测试只核对代数，
实际使用须另行提供对应频率的物理数据。
