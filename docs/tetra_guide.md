# Scalar guide sections | 共形端面标量导波

Install OS Photonics with NumPy and SciPy. Run outside the repository.
The second command takes arbitrary JSON of the same shape. Use a fresh
filename. The supplied two frequencies and all checks below are synthetic.

安装本包、NumPy 和 SciPy 后可在仓外执行。第一行使用新的文件名，第二行可接受同格式
自定义 JSON。下述双频输入和测试均为合成数据。

~~~sh
python -BI -m os_photonics.tetra_guide --example > guide.json
python -BI -m os_photonics.tetra_guide < guide.json
~~~

~~~python
from os_photonics import tetra_guide as g

case = g.example()
def basis(s):
    return g.modes(mesh=s["mesh"], boundary=s["boundary"], count=s["count"],
                   **s["materials"][0])

left, right = map(basis,case["sections"])
print(left["neff"], g.overlap(left=left,right=right)["matrix"])
print(g.solve(**case)["covered_gates"])
~~~

## Geometry and basis | 几何与基

Use [tetra_mesh.load or box](tetra_device.md). Pass section(mesh=...,boundary=...)
a named, conforming constant-z exterior group. It keeps bench x,y in nm and
takes each triangle's material from its adjacent tetrahedron. Holes have
the same zero boundary as the rim. Both zmin and zmax use +z propagation.
Within one segment this profile is extruded uniformly by length_nm, independent
of mesh depth. Consecutive profiles meet at a common reference plane. Change
the mesh coordinates to translate or rotate one in its plane.

由 tetra_mesh 导入或生成网格，section 取 z 恒定的共形外表组，保留台架 xy 纳米坐标，
逐三角形读取相邻体的材料。外缘和孔边均为零场。无论选哪端，均沿 +z 传播。段长
length_nm 独立给定，每段按截面均匀延伸，相邻端面的相位参考面重合。平移和旋转在
输入网格坐标中给出。

modes assembles the linear triangular finite element problem
(k² M[n²] − K) u = β² M u for one scalar weak-guidance component, with
consistent area mass M, gradient stiffness K, k = 2π f / c in rad/nm.
Supply real positive indices n by region at frequency_Hz. Optional dn_dHz
gives all regional derivatives in Hz⁻¹, default zero. In decreasing β order
retain up to count modes with β/k strictly above min_neff (default 0).
eligible counts before this truncation. field_nm_inv[vertex][mode] stores
complex pairs with unit integrated squared modulus over nm². The largest
nodal magnitude sets positive sign. group_index equals
u† M[n(n+f dn/df)] u / neff for simple modes. At a degenerate eigenvalue,
use a common scalar dispersion law or independently resolve splitting.
A degeneracy allows basis rotation. Re-register launch and receiver phases
if the mesh, frequency or numerical library changes.

modes 对单分量弱导标量方程做三角形一次元离散，M 为一致质量阵，K 为梯度刚度阵。
按区给正实折射率及可选频率导数，省略导数按零处理。按有效折射率从大到小取严格高于
min_neff 的前 count 个，eligible 为截断前满足条件的个数。逐点逐模复数用实虚对，模场
平方模在 nm² 上积分为 1，绝对值最大节点取正。上式群折射率用于单根，简并时须有共用
标量色散律或另解分裂。换网格、频率、数值库时须核对相位和简并子空间。

overlap takes two same-frequency mode records including any consistent
complex rephasing. It integrates right† left on triangle intersections by
fan triangulation and exact P1 product quadrature in floating arithmetic.
Zero extension accounts for displaced faces. Inspect common_nm2 and singular
values. Projection losses include clipping, discarded modes and basis error.
Small negative unmatched_J from roundoff stays visible. No power is assigned
to reflected, radiated or absorbed channels.

overlap 接同频模态记录，允许一致的复相位换基。异格交叠多边形分三角形，用一次元
乘积积分，窗外补零。矩阵为右基共轭转置乘左基，行对应输出。检查交叠面积和奇异值。
失配含裁切、截断与基误差，舍入引起的微负值照录，未区分反射、辐射和吸收。

## Pulse and receiver | 脉冲与接收

Each section gives a materials list with one row per known frequency.
Each line launches one rectangular envelope on [start_s,start_s+duration_s).
Use one incident_sqrt_W vector of complex pairs per distinct frequency, in
the retained input basis. Mode power is the squared amplitude. The carrier
is exp(iβz−i2πft) referenced to t=0. Each modal envelope travels by its own
group delay with no clock rounding. The solver splits at packet endpoints
and adds simultaneous amplitudes coherently before further propagation.
At the last plane the unit-or-smaller receiver vector projects by conjugate
transpose into a common coherent detector. It can include independent
spectral phases. covered_gates integrates the resulting squared modulus
over each [start,stop] in seconds using pairwise sinc factors for the beat.
Use a local time origin to resolve envelope widths and beat phase.

每段 materials 按频率精确查表。每个不同频率给一个矩形包络，输入复向量单位 √W，
按首段保留模序给定，时间参考为零。各模独立累加正向相位和群时延，按到达事件拆分，
同频重叠先相干叠加。末端 receiver 为范数不超过 1 的复向量，按共轭内积投影至共同
接收通道，可逐频配相。门限区间单位秒，异频拍频项逐对 sinc 积分，使用局部时间原点。

Check each line's input_J against unmatched_J, excluded_J and output_J
before detection. Missing frequencies and empty modal sets stop that line
with the remaining energy excluded. The overall status is then partial.
Covered gate energies omit these lines and their interference, so they give
neither upper nor lower bounds. computed only signifies propagation in the
retained basis. The example's 70 ps pulse has a 150.84 fs flight at 200 THz.

逐线检查输入、失配、排除、输出四项焦耳账。中途缺频或无保留模时停止该线，将剩余
能量列为排除，整体标记 partial。门能量也缺少相应干涉项，不能作为上下界。
computed 仅表示保留基内已求解。示例 200 THz 线上 70 ps 脉冲飞行约 150.84 fs。

Use small sections and short chains. The eigensolve is dense, face pairing
quadratic and packet counts can grow rapidly. Refine mesh, outer window,
mode count and axial slices separately. No open-boundary vector radiation,
moving-boundary work, envelope broadening, backward coupling or material
loss. Run python -BI tests/tetra_guide.py from the matching checkout.
For a 4 µm core of index 1.54 in an 8 µm square with 1.5 cladding, the
24-interval result 1.53078619 approaches the finite sine/slab value 1.53085864.

限小规模、短段链。稠密本征解、面配对及包络拆分成本高，网格、外窗、模数和轴向段数
需分别细化。暂缺开放矢量辐射、移动边界功、包络展宽、反向耦合及材料耗散。对应仓库
测试含有限方窗与分区平板解析对照，24 格平板结果和解析值如上。
