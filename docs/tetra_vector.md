# Vector end sections / 贴体端面矢量模

Install OS Photonics with NumPy and SciPy. Run in a fresh directory.
The CLI accepts the same JSON as modes. The example is synthetic.
安装本包、NumPy 和 SciPy 后在空目录执行。命令行接收 modes 的参数，样例为合成输入。

~~~sh
python -BI -m os_photonics.tetra_vector --example > section.json
python -BI -m os_photonics.tetra_vector < section.json
~~~

~~~python
from os_photonics import tetra_vector as tv
b = tv.modes(**tv.example())
field = tv.synthesize(basis=b, forward_sqrt_W=[[1,0],[0,0]],
                      backward_sqrt_W=[[0,0],[0,.5]], dz_nm=719)
print(tv.project(field=field, basis=b))
~~~

Use a [tetrahedral mesh](tetra_device.md) with a named horizontal exterior
boundary as in [scalar sections](tetra_guide.md). Supply frequency_Hz and
positive real isotropic index n by region. The cross section extends uniformly
in z, with perfect electric conductor walls on its rim and holes, μr=1.
Coordinates use bench x,y,z in nm. Both end groups use +z as forward.
The phasor convention is exp(iβΔz−i2πft) from the selected face at t=0.
modes returns up to count modes in descending neff above min_neff (default 0).
Nonreal squared indices outside a relative-plus-absolute 1e−10 imaginary
tolerance are reported separately and excluded. Resolve near-cutoff roots,
mode counts and degeneracies by refinement before assigning channels.

使用贴体网格的常 z 外表组，逐区指定正实各向同性折射率 n。截面沿 z 均匀延伸，
外缘和孔边为理想导体，非磁。台架坐标以 nm 计，两端均取 +z 为正向，时间与相位
参考如上。按有效折射率降序，取严格大于 min_neff 的前 count 个模。超出虚部容差的
非实有效折射率平方值见 nonreal_neff_squared，不参与投影。截止附近、模数与简并均需加密确认。

In coordinates scaled by vacuum wavenumber k, t represents transverse
electric Whitney edges oriented by increasing vertex id. Eliminate the P1
nodal longitudinal field Ez = −i D t/b, b = β/k, by weak divergence.
With vector mass M, scalar mass S, edge-gradient pairing G, curl Gram K
and subscript ε denoting n² weighting, D = Sε⁻¹ Gεᵀ. Solve
(Mε − K − G D)t = b² M t. Reconstruct H from curl E/(iωμ₀).
A largest edge coefficient sets the phase. Modes within 1e−10 in b are
orthogonalized in the flux metric. Save the basis with your amplitudes
since mesh or solver changes can rotate degenerate channels.

用真空波数缩放坐标。横向电场用全局顶点序定向的 Whitney 边元，纵向用一次节点元，
按弱散度消元。上式 M、S 为矢量与标量质量阵，G 为边基与节点梯度配对，K 为旋度
内积，ε 下标表示折射率平方加权。由法拉第定律还原磁场。最大边系数定相，近简并
按通量正交化。换网格或数值库可能改变简并基，复振幅应与原基一同保存。

E_V_m and H_A_m are peak phasors at 1 W forward power, indexed by
triangle, local corner in triangle order, xyz, mode, [real,imag].
synthesize combines complex √W amplitudes with opposite phase advances
over signed dz_nm. Reverse waves flip Ez and transverse H. Its output or
an external affine field on registered triangles omits the mode axis.
project identifies the two reference planes without further propagation,
using x,y triangle intersections, zero extension and exact quadratic
integration in floating arithmetic. For mode m, a± equals the integral
of (E × Hm* ± Em* × H)·z / 4 in m². retained_net_W sums |a+|²−|a−|².
The projection compares fields and imposes no junction matching conditions.
A backward component on mismatched meshes need not be physical reflection.

峰值复场按三角形、局部顶点、xyz、模序、实虚对排列，正向归一到 1 W。synthesize
按有符号距离给两个方向施加相反相位，反向翻转纵向电场和横向磁场，输入复振幅
单位 √W。所得场或外部同频分片一次场省略模序轴。project 将两参考面重合，按 xy
异格交叠区域二次积分，外部补零，无额外传播。保留净功为两方向模功之差。没有施加
接头匹配条件，异格反向投影不能直接当作反射。

Dense eigenanalysis and quadratic face pairing suit small sections. No
open radiation, lossy modes or automatic phase tracking. See below for junction matching.
Run python -BI tests/tetra_vector.py with OPENBLAS_NUM_THREADS=1.
The synthetic finite PEC slab TE value on 32×2 cells is 1.53370023
against 1.53372262 from matching a cosine to sinh in the cladding.
稠密求解及面配对限小规模。未含开放辐射、有损模或自动相位跟踪。下节另解倏逝匹配。
上述测试含均匀盒、有限平板解析对照、异格投影和独立中边功率积分。

## Nested PEC steps / 嵌套截面阶跃

~~~python
from os_photonics import tetra_vector as tv
case = dict(tv.example(), evanescent_count=4)
left = tv.modes(**case)
right = tv.modes(**dict(case, n={k: 1.02*v for k,v in case["n"].items()}))
s = tv.junction(left=left, right=right)
drive = [[1,0]] + [[0,0]]*(sum(s["channel_counts"])-1)
field = tv.trace(basis=right, side="right", scattering=s,
                 incident_sqrt_W=drive, distance_nm=100)
print(s["S"], s["unitarity_error"], field["z_nm"])
~~~

Use **step** or `python -BI -m os_photonics.tetra_vector --junction`
with a JSON object containing left and right modes **requests** for coefficients
alone. For repeated coherent drives keep the **results** of modes and pass
them to junction. The z faces coincide at the seam without a phase shift.
At the chosen frequency the left guide extends toward −z and the right
toward +z. Use registered xy coordinates, valid nonoverlapping triangles
and one aperture contained within the other (relative area tolerance 1e−10).
The rest of the broad face is PEC. For equal areas the left supplies the
narrow electric test basis. Exchanging meshes can change truncation error.

step 或上述命令行读取左右两个 modes 原始请求。反复驱动时保存两侧 modes 结果交给
junction。两参考面无延时对齐，左臂向 −z、右臂向 +z 延伸。需要同频、配准 xy、
内部无重叠的三角形与嵌套孔径（面积相对容差 1e−10）。宽侧多余面为理想导体。
等面积时左侧供窄侧电场测试基，调换异格可能改变截断误差。

modes with evanescent_count > 0 additionally keeps up to that many negative
real squared-index roots, slowest decay first, separate from neff.
The evanescent block uses β = iα (alpha_nm_inv in 1/nm), with forward
Im ∫(E × H*)·z/2 = flux_imag_W = ±1 W. Its isolated real power is zero.
min_neff applies only to propagating roots. A no_retained_mode status
refers to propagation. One side can be purely evanescent if it retains traces.

evanescent_count 正值另取至多指定个数的有效折射率平方为负实数的模，按衰减从慢到快排列。
倏逝块正向场以复功率虚部 ±1 W 归一，单个衰减波不输送实功率。
min_neff 和 no_retained_mode 仅指传播模。允许一侧只留倏逝模。

For narrow and broad incident vectors a,b and outgoing x,y, form
Cij = ∫(Eᵢ narrow × Hⱼ broad)·z/2 on clipped triangles in m² without
conjugation. D,G are diagonal self pairings (1 or −i flux_imag_W).
Solve D(a−x)=C(y−b), Cᵀ(a+x)=G(y+b). These test tangential H over
the aperture and tangential E over the broad face. S maps incident to
outgoing propagating amplitudes in √W, left then right, rows output,
columns input, complex pairs. outgoing_left and outgoing_right append
each side's outgoing evanescent rows to its own propagating rows.
trace uses the exact stored basis (sorted compact JSON digest), fields
as in synthesize, and nonnegative outward distance from the local face.
The incident amplitudes refer to the seam. Outgoing evanescent fields
decay as exp(−α distance). No incident evanescent drive.

按上式在交叠三角形以平方米积分，不取共轭。窄、宽两侧入射为 a,b，出射为 x,y。
分别在孔径匹配切向磁场，在宽端面匹配切向电场。S 按先左后右排列传播模，列入行出，
复数对表示，振幅单位 √W。outgoing_left/right 各自再附本侧倏逝行。trace 按原基
摘要核对，输入为接头处的传播模，按各侧面向外非负距离重建六分量，倏逝场指数衰减。
不含倏逝入射。

Inspect condition, maximum equation, reciprocity, unitarity and self Gram
errors. For each 1 W incident channel, common_E_jump_L2_V and
common_H_jump_L2_A integrate tangential jump norms on the common aperture
only. Algebraic conservation cannot certify modal convergence. Compare
meshes and retained orders, especially near cutoff. No open radiation,
lossy walls, non-nested apertures or edge singularity correction.
Run python -BI tests/tetra_vector_step.py. With five evanescent orders per
side a synthetic TE10 same-aperture through on 10×4 and 12×5 grids
still reflects amplitude 0.00754. See #1990.

检查条件数、方程与互易、幺正、自配对最大误差。逐个 1 W 入射的切向场跳量 L2
范数仅积公共孔径。守恒不保证收敛，需改变网格与保留模数，尤其在截止附近。
不含开放辐射、损耗壁、非嵌套孔径或棱边奇异修正。上述合成测试两侧各留五个倏逝模，
同截面异格直通仍有反射振幅 0.00754，见 #1990。

## Bidirectional PEC cascade / 多接头倏逝级联

~~~python
from os_photonics import tetra_vector as tv
q = dict(tv.example(), evanescent_count=3)
b = tv.modes(**q)
drive = [[1,0]] + [[0,0]]*(2*len(b["neff"])-1)
chain = tv.cascade(sections=[q,q,q], lengths_nm=[250], incident_sqrt_W=drive)
print(chain["S"], chain["seams"][1]["left"]["field"]["z_nm"])
~~~

Run `python -BI -m os_photonics.tetra_vector --cascade` with the same
JSON keywords. Supply two semi-infinite leads and any number of uniform
interior sections in +z order, each a modes request at one common frequency.
Only interior sections have lengths, in nm, nonnegative. Register x,y as for
junction. The first seam defines z=0, overriding the mesh face heights.
Adjacent apertures default to nested matching. See apertures below. Retain at least one trace per section
and a propagating channel on at least one external lead. For a below-cutoff
barrier request positive evanescent_count. A section with all its open
channels truncated does not model a physical cutoff.

以上参数也可用 JSON 传给上述命令行。sections 沿 +z 排列，各为同频 modes 请求。
首尾为半无限引线，仅中间的均匀段按序给非负长度（nm）。首缝 z=0，忽略各截面原 z，
xy 配准同 junction，默认逐缝嵌套，非嵌套见下节。每段至少保留一个迹，外侧至少有一个传播通道。
截止段需留倏逝模，不能将人为截掉传播模当作物理截止。

The global linear system uses the two weak equations above at every seam.
Both directions across each interval multiply by exp(iβL) or exp(−αL).
No growing exponential is formed. External incident evanescent amplitudes
are zero. S and the optional coherent drive follow the junction port order.
For each seam and side, forward (+z) and backward (−z) matrices map the
same external incident vector to amplitudes at the seam. Rows follow
mode_counts per section, propagating then evanescent. When driven, field
gives total E and H on that side in synthesize format. Opposite evanescent
waves can carry real power through interference. Integrate the total field
to check this contribution.

逐缝弱式联立，沿两个方向均使用上述相移或衰减因子。外部倏逝入射为零。
S 和可选驱动顺序同 junction。每缝两侧的 forward、backward 分别映射同一外部驱动
到缝处正向和反向振幅，行序先传播后倏逝，数量见逐段 mode_counts。给驱动时另返回
与 synthesize 同格式的 field 总场。相反方向倏逝波干涉可传实功率，应按总场积分。

Run `python -BI tests/tetra_vector_cascade.py`. In synthetic TE10 tunneling,
a 370 nm barrier of index 0.8 between index 1.5 leads in a 750 × 325 nm PEC
box at 200 THz gives transmission amplitude 0.55268+0.27023i vs
0.55266+0.26883i from scalar continuity. This is an ideal single-frequency
index model. Limits above apply. Inspect global condition, match_error,
unitarity and aperture jumps. Dense storage grows quadratically in total
trace count. Singular systems can fail at trapped modes.

合成 TE10 截止隧穿测试使用上述单频理想折射率，透射复振幅与标量连续条件对照。
适用限制同上，需检查全局条件数、残差、幺正及逐缝跳量。稠密存储随总迹数平方增长，
局域束缚态处可能奇异。未含开放辐射。

## Offset sections and open ends / 偏心接头与开放端

~~~python
from os_photonics import tetra_vector as tv
def box(x, width, decay=5):
    return dict(rectangle=dict(width_nm=width, height_nm=325, cells_xy=[8,3],
                               origin_nm=[x,0]), n=1.5, frequency_Hz=200e12,
                count=4, evanescent_count=decay)

splice = tv.cascade(sections=[box(0,750),box(180,750)], lengths_nm=[],
                    apertures=[box(180,570,3)])
end = tv.radiate(section=box(0,750), exterior_n=1., incident_sqrt_W=[[1,0]])
print(splice["S"], end["radiated_W"], end["truncation"])
~~~

Any modes request can use rectangle and scalar n in place of mesh, boundary
and regional n. origin_nm is the lower left xy corner (default zero), z=0.
The two calls above are separate experiments. For non-nested cascade seams,
supply one entry per seam in apertures, null for nested matching or a modes
request for the exact xy intersection. Its E modes are independent test
functions on a zero-thickness window. Its index sets a trial basis only.
For H coupling matrices C₁ and C₂ from the window E to each lead H, set
C=[C₁ C₂] and D to the combined diagonal self pairing. Enforce
C(out−in)=0 and D(out+in) ∈ range(Cᵀ) by a complete QR factorization.
Refine the leads to support all window traces. Rank loss is rejected.
Outside the opening the wall remains PEC.

所有 modes 请求均可改用矩形尺寸、左下角 xy（默认原点）、网格数与标量折射率，
参考面 z=0。上述两个计算相互独立。级联逐缝给 apertures，嵌套缝可填 null，
非嵌套缝填两截面交集的独立 modes 请求。零厚孔的折射率仅用于构造电场测试基。
以上式在公共孔匹配磁场，并将两侧电场约束到同一个孔径迹空间，孔外为理想导体。
两侧分别需要足够多的迹，耦合阵缺秩会拒算。

Use `python -BI -m os_photonics.tetra_vector --radiate` with the JSON
keywords of radiate. One guide ends flush with an infinite PEC flange at
its reference face, opening into a nonmagnetic homogeneous lossless +z
half-space of index exterior_n. Excite propagating modes from −z as above.
Let F be the tangential modal E Fourier integral with exp(−iq·x), computed
on each triangle by tensor Gauss quadrature after a Duffy map (triangle_order
3). In the azimuthal TE and radial TM frame the outward admittances are
n/(μ₀c) times b and 1/b, where b=kz/k, k=2πfn/c, Im b≥0. Integrate
Y=∫ F† diag(Y_TE,Y_TM) F d²q / [2(2π)²]. Use azimuth_count evenly spaced
directions (32, even), and radial_order Gauss points (12) on each of
b∈[0,1] and b=i[0,evanescent_limit] (default limit 4).
Solve (D+Y)(in+out)=2D in. S retains the propagating reflection rows,
outgoing appends the decaying rows. angular_bins contains integrated W per
node, in azimuth_rad order from +x toward +y, with θ from +z.

命令行参数与 radiate 相同。波导齐平终止于无限大理想导体法兰，从 −z 侧入射，
+z 外侧为给定实折射率的无损非磁半空间。对三角形切向电场作傅里叶积分，按上述
方位 TE、径向 TM 导纳同时求解开放端反射和孔口场。径向使用传播与倏逝两段高斯积分。
S 只含传播反射，outgoing 另附倏逝行。角格输出为各积分点贡献的瓦数，
方位从 +x 向 +y，极角从 +z 起算。

Imaginary powers use E×H* along +z. guide_evanescent_imag_W excludes
standing-wave interference of incident and reflected propagating modes.
balance_W checks real power in the retained system only. residual_E2_V2
is aperture ∫|Eₜ|² dA minus the sampled Fourier norm by Parseval. This
signed diagnostic includes quadrature error. Omitted power remains unknown.
Compare mesh, modal counts, spectral cutoff and quadrature independently.
No edge correction, open lateral walls or feedback through a cascade.

虚功率取 +z 方向 E×H*，波导倏逝项不含传播驻波干涉。实功率余额只核保留系统。
截断项中的电场平方积分差用帕塞瓦尔关系估计未积分部分，带符号且含求积误差，
未知功率留空。应分别加密网格、模数、谱截断与求积。未含棱边修正、开放侧壁或
级联反灌。跨算例比较复振幅需先按模场配相。

Run `python -BI tests/tetra_vector_open.py`. At the synthetic dimensions
above on 12×5 cells with only TE10 retained, r≈0.55494+0.10221i against
0.55254+0.10260i from an independent cosine aperture transform with the
same cutoff. 合成单模对照使用同一谱截断的连续余弦孔径独立积分，非实测。

## Loaded chain and lateral windows / 开放端反灌与侧壁窗

~~~python
from os_photonics import tetra_vector as tv, tetra_mesh
lead = dict(rectangle=dict(width_nm=750,height_nm=325,cells_xy=[8,3]),
            n=1.5,count=4,frequency_Hz=200e12,evanescent_count=4)
chain = tv.cascade(sections=[lead,dict(lead,n=.8)],lengths_nm=[211],
                   radiation=dict(exterior_n=1.2),incident_sqrt_W=[[1,0]])
print(chain["radiation"]["evanescent_net_W"],chain["radiated_W"])

mesh = tetra_mesh.box(axes_nm=[[125*i for i in range(7)],[0,100,200,325],
                               [0,100,200,300,450]],
                      regions=[[["g"]*4 for j in range(3)] for i in range(6)])
window = tv.sidewall(mesh=mesh,n={"g":1.5},frequency_Hz=200e12,count=3,
                     evanescent_count=3,incident_sqrt_W=[[1,0],[0,0]],
                     opening="xmax",radiation=dict(exterior_n=1.))
print(window["outgoing_W"],window["radiated_W"])
~~~

Use --cascade or --sidewall with the respective keyword object on stdin.
For cascade, adding radiation (exterior_n and optional quadrature settings
as in radiate) replaces the right external port with a finite final segment.
Append its length to lengths_nm. Only left propagating channels drive the
system and S now contains reflection. With P the diagonal segment advance,
the last seam sees P[(D+Y)⁻¹2D−I]P, including **both** directions of every
retained evanescent trace. radiation.forward and backward refer to the
flange. With a drive, compare propagating_net_W + evanescent_net_W there
with radiated_W. Check guide_imag_W against exterior_evanescent_imag_W.
For both solvers radiated_gram is G for incident column a giving a†Ga watts,
and unitarity_error tests S†S + G against identity.

上述两个命令行分别读取示例的具名参数对象。级联给 radiation 时，末段改为有限长度，
在 lengths_nm 末尾增加其长度。只从左侧传播模驱动，S 只含反射。按上述矩阵在末缝
联立传播模与双向倏逝波。末端振幅以法兰为参考。比较传播净功率加倏逝干涉净功率与
辐射功率，虚部另核。两个入口均将辐射二次型计入幺正残差。

sidewall is a separate 3D solve. Use the same real indices and mode settings
at both z ends (left and right name the groups, default zmin and zmax).
The tetrahedral region labels at each port extend into the corresponding
semi-infinite lead. Drive and S follow junction order at the actual mesh
planes. outgoing_W lists individual propagating powers. All other surfaces
are PEC except one named group on the maximum x or maximum y plane, with
an infinite PEC flange and the same half-space model. Omit both opening
and radiation for a closed wall. The azimuth axes are y,z or z,x respectively.
Substitute modal line voltages at the ends of the Whitney curl-curl system
and constrain rim edges to zero. Divide the volume matrix by −2iωμ₀,
add D on end coordinates and Y on free window edges, and drive the ends
with twice each incident propagating amplitude. center_E_V_m and center_H_A_m
are peak fields in tetrahedron order. Check mesh, end basis, Fourier
cutoff and quadrature separately. No simultaneous end and side openings,
lossy media, unbounded lateral guide modes or edge singularity correction.

sidewall 单独求解三维体。两端组取 z 最小、最大面，按端面相邻材料向外无限延伸，
同一实折射率字典与模数设置。参考面为网格原端面，驱动和 S 排列同 junction。
逐传播通道列出出射功率。仅在 x 最大面或 y 最大面给一个边界组作开窗，外侧无限
理想导体法兰，方位轴分别是 y,z 或 z,x。省略 opening 和 radiation 得封闭侧壁。
按上述弱式替入端面模电压与窗口边导纳。逐体心输出峰值复场。两种开放边界目前不能
同时使用，未含无限横向开放导模、有损介质和棱边奇异修正。

Run tests/tetra_vector_load.py and tests/tetra_vector_wall.py with python -BI.
Synthetic TE10, single trace, 211 nm cutoff extension gives r≈0.35237−0.24478i
against 0.35276−0.24899i using continuous axial constants with the same
single-pattern load. The side-window check reconstructs tangential E from
volume E,H and integrates with different sampling. The x opening changes
from 0.05943 to 0.06460 W with mesh refinement, unresolved in #1990.
合成截止段使用同一口径导纳、独立连续传播常数。侧窗以体场重建并独立采样核查读出，
网格差未决。均非实测。

## Reusable two-port windows / 可复用双向侧窗

~~~sh
python -BI -m os_photonics.tetra_vector --wall-example > chain.json
python -BI -m os_photonics.tetra_vector --wall-chain < chain.json
~~~

~~~python
from os_photonics import tetra_vector as tv
q = tv.wall_example()
wall, gap = q["segments"]
port = tv.wall_operator(**wall["sidewall"])
q["segments"] = [{"operator":port},gap,{"operator":port}]
result = tv.wall_chain(**q)
print(result["S"], result["outgoing_W"], result["radiated_W"])
~~~

Use --wall-operator with sidewall settings without incident_sqrt_W.
Save the JSON result with its original inputs. Reuse unmodified in
wall_chain, which also takes raw sidewall settings or a uniform modes
section and nonnegative length_nm. Each block has two planes in +z order.
Stack blocks from z=0, preserving local lengths and registered xy.
Internal seams use cascade matching including optional apertures.
External channels and drive follow cascade, with an optional radiation
load directly at the last plane. A uniform section adds a spacer.

用 --wall-operator 读取去掉驱动的 sidewall 输入。将 JSON 结果和原输入一起保存，
可原样复用。wall_chain 也接收原始侧窗设置，或 modes 截面与非负长度组成的均匀段。
各段两面沿 +z 排，从 z=0 开始拼接，保留段长与 xy 配准。内部接缝、可选孔径、
外部通道与驱动同 cascade。可将 radiation 负载直接接在末面，或用均匀段延长。

full_S maps all incoming √W coefficients to outgoing at both mesh planes,
left then right and propagating then decaying per side. Keep both bases.
With D as above, each input drives the volume by 2D. Check DS against
SᵀD and the Hermitian part of (I+S)†D(I−S) against full_radiated_gram.
In the assembled chain each segment's incoming and outgoing matrices map
the **external** drive into that same local order. net_in_W includes
reactive interference at each port. Segment and terminal radiated_gram
use the external drive and add to the total. S contains only external
propagating channels. Check balance_W, unitarity_error, local power_error
and global condition. Only trusted, consistently normalized operators
are supported. Separate blocks and the end have isolated exterior regions.
Interference between blocks travels through the guide. For a shared
half-space, group coplanar openings on one mesh into one wall boundary.
No open transverse lead modes, material loss or external return path
between different flanges.

full_S 将两端所有入射复振幅映到出射，单位 √W，先左后右，每侧先传播后倏逝。
须保留两端基。按上式用带符号导纳驱动体场，核对互易及含倏逝干涉的功率二次型。
级联逐段 incoming 和 outgoing 把外部驱动映到同序局部振幅，net_in_W 为两端各自流入净功率。
逐段及末端的辐射二次型已转到外部基，可直接相加。S 只含外部传播通道。
检查功率余额、幺正、局部功差和整体条件数。仅复用可信且归一一致的原算子。
不同段及末端外域独立，段间通过导波干涉。共用半空间的共面窗可在同一体网格合并为一组。
未含横向开放引线模、材料损耗或不同法兰间外域回传。

Run tests/tetra_vector_chain.py. With 1 W incident the synthetic example
gives 0.08348 W at the side and 0.87662 W at the end. Two single-mode
windows without an end load give 0.09209 and 0.07783 W total radiation
for 80 and 430 nm gaps. A geometric round-trip sum uses the same local
FEM amplitudes, checking composition only. Mesh sensitivity remains in #1990.
上述为合成结果，单模多次反射求和复用局部有限元振幅，只检验级联。网差未决，非实测。
