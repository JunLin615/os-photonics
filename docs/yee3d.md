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
trace includes wall echoes. See the finite-time vacuum option below.

安装 NumPy 后按示例运行。以低角点为原点，xyz 等距立方格，六面理想导电壁。
真空中按零起算 ijk 指定非色散介电常数与电导率。Courant 数严格介于零与
1/√3。零初场，逐边输入半时间步实电流密度，按轴名和边起点定位，电流叠加，
脉冲可留静电荷。探针返回每步结束时的边电场。可选末场按分量、x、y、z 排列，
磁场落后半步，位于面心。每体元按平行四边的中点场平方平均积分欧姆损耗。
源功、焦耳损耗和交错储能的差额仅核算法，不能替代加密检查。时序含壁面
回波，短时开放选项见下，尚无宽带材料色散。

## Finite-time open vacuum / 有限时窗开放真空

Add vacuum_padding in cells on every side. The original shape and indices
still define the region of interest. Keep drives and probes off its tangential
boundaries. Allocate enough room before starting. Memory scales with the
product of the three padded dimensions. A pad of steps+1 always suffices.
For each drive let t be the zero-based first nonzero current sample (steps
for a dark drive). The distance in indices from its padded lower node to
each box wall must be at least steps−t+1. Otherwise the request is refused.

A pair of staggered curls can expand edge support by at most one index
per axis per step. This conservative condition keeps even the terminal
magnetic update away from the wall. Thus the finite record agrees with
the unbounded discrete lattice for zero initial fields. Compare with
larger padding in tests/yee3d.py. For long histories the required volume
can be impractical. This is not a compact absorbing boundary.

Saved fields are cropped to the original box. The global invariant includes
the surrounding vacuum. region_stored_J averages edge squares over the four
parallel edges in each cell and magnetic products over opposite faces.
outside_stored_J is the remainder, including reactive fields. It does not
measure asymptotic radiation or irreversible loss.

每侧添加 vacuum_padding 格真空，仍按原域编号并裁回末场。每步交错旋度
沿各轴最多扩展一个格号。首个非零样本序号为 t 的源边起点到各外壁至少
留 steps−t+1 格，包含末次磁场更新余量。不足则拒绝。零初场下保证有限
时窗内与无限离散格一致。内存随扩展后三维体积增长，长时需另用吸收边界。
域内按四条平行边及相对两面分配离散储能，域外差额含反应场，不能当作
远场辐射或不可逆耗散。
