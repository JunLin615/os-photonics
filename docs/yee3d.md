# Finite vector transients / 三维瞬态场

Install NumPy. Run a synthetic conductive inclusion in a closed cavity.

~~~sh
python -I -m os_photonics --python-example yee3d | python -I -m os_photonics.yee3d
python -I tests/yee3d.py
~~~

Call yee3d.solve with a rectangular shape in cells along x,y,z, cubic
pitch_nm and courant = c dt / dx strictly between zero and 1/√3.
The origin is the low corner. All six walls are perfect electric conductors.
Fields start at zero. Vacuum surrounds distinct cells at zero-based ijk
with real epsilon_r >= 1, sigma_S_m >= 0 and vacuum permeability. Use
nondispersive materials only over the drive bandwidth. No optical constants
are inferred from a single complex index. The vacuum convention here uses
c = 299792458 m/s and μ₀ = 4π × 10⁻⁷ H/m.

Each drive supplies a real J_A_m2 array of length steps at times
(j+1/2) dt, j starting at zero. The current enters Ampère's law as −J.
Currents add. Supply axis x, y or z and the lower node ijk of the electric
edge. Tangential boundary drives and probes are excluded. A pulse can
leave static charge. Probes return E_V_m at times (j+1) dt. For save_fields
the final Cartesian component arrays use [component][x][y][z], E on edges
at steps dt and H on faces at (steps−1/2) dt. Component i of E shifts by
half a pitch along i, H by half a pitch along both other axes.

Use centred Ohmic current and the arithmetic mean of four adjacent cells
at each free edge. Each cell integrates σ times the sum over axes of the
mean squared midpoint E on its four parallel edges, times volume and dt.
dissipated_J assumes local Ohmic loss. work_J integrates −J·E with the
same midpoint. stored_J uses εE²/2 plus μ times the product of magnetic
samples bracketing E divided by two. This discrete invariant makes
balance_J sensitive to time staggering and material assignment. It cannot
test spatial accuracy. Vary resolution, time step and run length. A time
trace includes wall echoes. This model has no outgoing boundary.

安装 NumPy 后按示例运行。以低角点为原点，xyz 等距立方格，六面理想导电壁。
真空中按零起算 ijk 指定非色散介电常数与电导率。Courant 数严格介于零与
1/√3。零初场，逐边输入半时间步实电流密度，按轴名和边起点定位，电流叠加，
脉冲可留静电荷。探针返回每步结束时的边电场。可选末场按分量、x、y、z 排列，
磁场落后半步，位于面心。每体元按平行四边的中点场平方平均积分欧姆损耗。
源功、焦耳损耗和交错储能的差额仅核算法，不能替代加密检查。时序含壁面
回波，未实现开放边界或宽带材料色散。
