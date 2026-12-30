# Angularly varying dielectric shell / 角向非均匀介质球壳

[Single-winding Green function / 单绕数格林函数](winding_green.md)

Use Python, NumPy and SciPy ≥1.15. From a matching checkout install with
`python -m pip install --no-build-isolation .`. The Python solver has no
Node dependency. The independent Mie checks use Node 18+.

```python
import numpy as np
from os_photonics.vector_shell import solve

def index(p):
    ramp = 2*np.linalg.norm(p, axis=-1)-1
    return 1.5+.01j+.003*ramp*p[..., 0]

row = solve(radius_nm=142.08, wavelength_nm=532, core=1.5+.01j,
            shell_index=index, counter=1j, spin=1, irradiance_W_m2=1000,
            order=10, radial=14, polar=22, azimuth=45)
print(row["axial_N"], row["torque_Nm"], row["net_W"], row["heat_W"])
print(row["power_W"][row["m"] != 1].sum())
```

The sphere in vacuum is centred at zero. Its uniform core extends to R/2.
The shell callback receives normalized Cartesian points of shape
(radial, polar×azimuth, 3) and returns one absolute index per point. Use
passive isotropic nonmagnetic media, exp(−iωt) and the common laboratory
Jones vector (x+i spin y)/√2 for both beams. Forward irradiance is for
+z alone. counter is the complex −z amplitude at the origin.

### Method

Use t=kr and angular gradient U of each complex orthonormal spherical
harmonic divided by L=√(l(l+1)). Set V=r̂×U. Scale H by vacuum impedance.
Write e and h for tangential E and H coefficients multiplied by t. The
curl equations eliminate the radial fields and give

    eU′ = i hV − i L ε⁻¹ L hV / t²
    eV′ = −i hU
    hU′ = −i (ε e)V + i L² eV / t²
    hV′ = i (ε e)U

Project pointwise multiplication by ε=n² in the vector basis and by
1/ε in the scalar basis. The order of operations matters. Solve the
uniform part by Gauss collocation in radius. Enforce regular Bessel
waves in the core and outgoing Hankel waves for the scattered field.
Iterate the remaining contrast terms. The stopping metric is the relative
L2 change across stages and both endpoints. Failure raises ArithmeticError.
Use weak departures from the core index. Neither convergence at high
contrast nor accuracy between quadrature points is guaranteed.

far_nm contains the complex θ,φ coefficient of exp(ikr)/r in nm on
ascending Gauss cosines and uniformly increasing azimuth from zero.
power_W gives scattered watts by integer m about z. Axial force uses
the difference of the two extinct powers minus the scattered first
moment, divided by c. Axial torque uses spin times total extinct power
minus the m-weighted scattered power, divided by ω. net_W uses external
flux and heat_W integrates material loss through the core and shell.

### Independent checks

Run `python -I tests/vector_shell.py`, `python -I tests/graded_sidebands.py`
and `OPENBLAS_NUM_THREADS=1 python benchmarks/vector_shell.py`.
[Fixed synthetic protocol](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8224715910).
On the example and its sign reversal, nonincident orders carry 9.867e−17 W.
Replacing x/R by Re[((x+i y)/R)³] gives 1.798e−18 W. All six cases passed
the 8→10 multipole and joint radial/angular refinement limits. The maximum
relative complex sideband slope discrepancy against reciprocal volume
integration was 1.77e−9. Uniform and radial cases agreed with a separate
radial ODE to 1.4e−33 N in force. These are numerical comparisons only.
Inspect independent refinements and balance for your own profile.

### 中文说明

球心在原点，内半径为外半径的一半。回调函数接收按外半径归一化的三维坐标，
逐点返回被动、各向同性、非磁性材料的复折射率。真空波长和半径单位为纳米。
两束光在同一实验室坐标系使用相同圆偏振，正向辐照度以 W/m² 给出，反向
复振幅以中心为参考。用矢量球谐函数展开切向场，以径向高斯配点满足球心
正则与外部出射条件，迭代介电常数差异。适用于相对核心折射率的弱扰动。

输出包括轴向力、绕 z 轴的力矩、外部净流入功率、体吸收、各方位阶散射
功率及远场复振幅。上例非入射阶约为 9.867e−17 W。三次扰动为
1.798e−18 W。六组合成加密对照通过，四个角模的一阶导数另用互易体积分核对。
迭代停止不能替代角向、径向和多极阶数加密，也不构成实测验证。

### Comparing voxel estimates / 体素对照

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/angular_shell.py` after
installation. [Fixed cases](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8224809570).
The input material is defined in the beam frame and rotated with it.
The voxel row uses all four interaction corrections, matched subtracts
the uniform voxel amplitude and restores the homogeneous Mie amplitude.
Linear adds only the two first-order angular channels to the homogeneous
Mie field. Remainder adds the nonlinear part of the voxel amplitude to
linear, following the [radial comparison](graded_spatial.md). The new
harmonics have vanishing first-order co-polar extinction by azimuthal
orthogonality. For the control slope use the independent reciprocal
product with the same radial envelope, without sampling the nonlinear
vector-shell result. No tilt or radial amplitude was fitted.

Read each JSON line in keys order. The mode arrays cover −20 to 20.
The total absolute modal discrepancy includes m=1. The relative modal
discrepancy excludes it and divides by nonincident power. Both must pass,
including when the latter power is below the absolute cap. The local heat
field is null for the two hybrid slope models.

All 24 comparisons resolved. Joint passes for j=1 and j=3 respectively
were voxel 0/12 and 0/12, matched 7/12 and 4/12, linear 0/12 and 12/12,
remainder 12/12 and 6/12. The six remainder misses were all j=3 at six
cells, plus seven cells on [125]. Relative nonincident errors passed, but
the total modal L1 reached 1.245e−17 W. Adding an approximate nonlinear
response can worsen the estimate.

保持波束坐标系内的扰动不变，比较两种旋转、三个格数和正负扰动。
一次与三次角向扰动分别联合通过：原体素 0/12、0/12，均匀背景差分
7/12、4/12，只用连续一阶项 0/12、12/12，加回体素余项 12/12、6/12。
后者的六个失败都在三次扰动，非目标阶相对误差达标，但含入射阶的
逐模误差和超限。不能根据留出结果事后切换算法计分。

## Interior samples and volume heating / 内场与体热源

Set samples=True in solve. The samples dictionary has Cartesian points_nm,
positive weights_nm3, complex Cartesian electric vectors normalized to the
forward field amplitude, and local density_W_nm3. In each half of the
radius the order is increasing radius, increasing polar cosine and then
azimuth varying fastest. Use the individual quadrature weights even near
the centre. These points represent volume integration, with no implied
cubic cell edges.

```python
from os_photonics.shell_heat import point_heat, deposit
# row from the example above with samples=True
v = point_heat(row, source="synthetic sphere")
grid = deposit(points_m=v["points_m"], power_W=v["power_W"],
               origin_m=[-300e-9]*3, spacing_m=[75e-9]*3, shape=[8]*3)
```

point_heat assumes all absorbed power thermalizes locally. Supply center_m
and axes_bench (rows are optical unit axes in the bench frame) for a rigid
placement. SI arrays include weights_m3, density_W_m3, power_W and points_m.
For zero power centroid_m is None. Check optical refinement, total_W and
net_W before transfer. deposit uses trilinear interpolation weights to
assign point powers to eight cell centres, conserving total and first
moment. It rejects points outside the convex hull of centres. Thermal
generation_W_m3 is flat with x varying fastest. Add boundary conditions
and conductivity before invoking the thermal solver.

Run `python -I tests/shell_heat.py` with Photonics alone. The radial
interior reference gives relative weighted L2 error 8.32e−15 rounded up.
With [Physics 6640724](https://github.com/JunLin615/os-physics/tree/6640724d076beecd9e9057b9f5f305aaa5936d04)
on PYTHONPATH run `python examples/shell_heat.py`.
[Fixed synthetic cases](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224847367).
The cube side is L=4R with homogeneous conductivity k=1 W/m/K. The
lower face is at 300 K. Other faces are insulated. For a source at
depth z from that face, integrating the one-dimensional Green function
min(z,z′)/(kL²) over observation depth z′ gives mean rise per watt
(Lz−z²/2)/(kL³). The transverse average obeys this one-dimensional
equation even for a nonuniform source. Evaluate it before and after
deposition, then compare with the finite-volume mean. For both material
harmonics and both placements the 4³ grid passed the 1% total budget
but failed both separate components. Mapping changed the mean by
−1.25 to −1.37% and thermal discretization added 2.04 to 2.11%.
Both 8³ and 12³ passed all three limits in all four cases. The maximum
difference between sink and optical watts was 4.0e−20 W. This functional
does not measure peak temperature or local accuracy.

在 solve 中加 samples=True 获取电场、体积权重和吸收密度。point_heat
按吸收全部就地转热换算至台架坐标和国际单位，deposit 采用三线性权重
分配到八个体格中心。格心凸包外的点会报错。体积分点没有立方体边长，
也不能作为表面热源直接投影。例中冷端距热源为 z，体平均温升可由解析
权重独立计算。4³ 网格的分配与热离散误差相消，总误差达标但两分项
均超限。8³ 和 12³ 的四例均达标。此处只验证体平均值，未验证峰值。

## Vector force and torque / 三维力与力矩

Read force_N and torque_vector_Nm in the optical xyz frame about the sphere
centre. The existing axial_N and torque_Nm remain scalar z components.
For an independent surface integral of the same scattered multipoles use

```python
from os_photonics.vector_shell import surface_stress
check = surface_stress(radiation=row["radiation"], surface_nm=250,
                       polar=24, azimuth=49)
```

For force the incident waves have no transverse momentum. Integrate the
outgoing direction times intensity and use signed extinction along z.
The angular momentum operators act on both U and V families at fixed l.
The raising operator maps m to m+1 with factor √[(l−m)(l+m+1)].
Apply Jx and Jy to the scattered field before taking its interference
flux with the incident beams. Subtract the outgoing expectation of each
operator and divide by angular frequency. The alternative stress integral
reconstructs outgoing electric and magnetic waves on a vacuum sphere,
adds both incident plane waves and removes the incident-only traction.
Neither method resolves a local material load distribution.

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/shell_momentum.py`.
[Fixed checks](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8224928657)
cover both signs of the two perturbations above. All components passed
refinement, two stress radii and a held 37° rotation. Maximum discrepancies
were 1.70e−30 N and 2.69e−39 N m rounded up. For the positive j=1 example,
transverse force is (−2.873, 31.07) ×10⁻²⁴ N, transverse torque
(0.4281, −15.72) ×10⁻³⁰ N m. At j=3 the transverse components are
consistent with zero by symmetry. Assign no sign inside the numerical floors.

force_N 和 torque_vector_Nm 为光学坐标系的三分量合力与绕球心力矩。
原有标量仍表示 z 分量。可在不同包围球面独立积分真空麦克斯韦应力，
另用旋转算符作用于出射球模验证。两种方法共用同一散射解，不能据此
推断材料表面的局部载荷。四组合成例通过两半径、加密和 37° 旋转对照。
三次扰动的横向分量在数值误差内与零相容，不判方向。

## Rigid support loads / 刚体等效载荷

For a rigid support choose at least three noncollinear attachment points.
Call os_photonics.rigid_loads.distribute with force_N and torque_Nm
about center_m in the optical frame, axes_bench as above, a source string
and points_m already in bench coordinates. The transfer entry is ready
for the Physics force contract. This method minimizes the sum of squared
point forces subject to the specified resultant and moment. It moves the
moment to the attachment centroid and scales lever arms by their RMS
length before solving. Inspect condition, span_m and both residuals.
Small arms can require large cancelling forces even for a good condition
number. Use audit on the receiving nodal loads to reject missing or
ambiguous samples and compare work for three unit translations and three
unit rotations. Check error components at both the centre and bench origin.

Use this representation for rigid motion only. Self-equilibrated loads
can change strain without changing any of the six work tests. A deformable
support requires independent evidence for the physical load distribution.

Run `python -I tests/rigid_loads.py` and, with the same pinned Physics
as above, `python examples/shell_loads.py`.
[Fixed transfer](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224987030).
A translated 37° frame, four synthetic angular profiles and two support
layouts give eight transfers. The largest component errors were below
3.12e−36 N and 1.36e−41 N m. Removing one patch failed coverage as expected.
These are mapping residuals, independent of optical prediction error.

把光学坐标系下绕球心的力矩和总力映射到至少三个不共线的台架点。
最小平方范数解保持刚体平移和转动的虚功。需检查支承跨度、条件数、
漏映射和双原点力矩误差。八组合成传递通过，移除一个接收面后检测到
遗漏。等效点力不能用于预测柔性变形或局部应力。

## Coherent plane waves and focus / 相干角谱与聚焦

Instead of spin and counter, pass waves=(directions, fields) with N×3
unit vectors and N×3 complex transverse electric vectors at the sphere
centre. irradiance_W_m2 is the vacuum irradiance of a unit plane wave
in this normalization. Include any quadrature weights and phases in the
field amplitudes. The entrance drives add coherently. Extinction momentum
uses a separate incident sum weighted by each propagation component.
The individual ray powers need not add to the net inward flux.

```python
from os_photonics.shell_beams import cone
beam = cone(wavelength_nm=532, power_W=.001, na=.8, basis="radial",
            charge=1, focus_nm=[25, -12, 40], radial=12, azimuth=33)
row = solve(**beam, radius_nm=142.08, core=1.5+.01j, shell_index=index,
            order=10, radial=14, polar=22, azimuth=45)
print(row["force_N"], row["torque_vector_Nm"])
```

The cone follows [voxfocus](voxfocus.md), with uniform amplitude per
steradian and radial or azimuthal polarization. The reference irradiance
is power divided by vacuum wavelength squared in SI. Vary the entrance
quadrature separately from scattering resolution, especially with phase
winding or a displaced focus. In this mode axial means lab z, and m is
also about lab z. The returned power_W array contains scattered light only.

Run `python -I tests/shell_beams.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/shell_focus.py`.
[Eight synthetic comparisons](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8225035675)
passed refinement and stress limits. Four uniform cases agreed with
miefocus absorbed and scattered watts within 1.90e−19 W. The four displaced
angular materials have stress and refinement checks only.

用 waves 提供相干平面波方向和横向复电场，取代 spin 与 counter。相位参考
在球心，积分权重并入振幅。聚焦光锥按单位立体角等振幅，参考辐照度为功率
除以真空波长平方。入瞳和散射解需分别加密。八组合成例均通过加密与应力检查，
其中四个均匀球另与独立聚焦米氏解比较吸收和散射功率。

## Installed comparison / 安装后复算

```sh
python -m os_photonics --python-guide shell_study
python -m os_photonics --python-example shell_study | python -m os_photonics.shell_study
```

The synthetic example compares two grids without a source checkout or
Node. Install NumPy and SciPy ≥1.15 in the same Python environment.
An unavailable numerical backend returns unsupported. Python callers can
use os_photonics.shell_study.compare with the example keyword arguments.

core and each amplitude are [real, imaginary] index pairs. In normalized
coordinates X=x/R and Y=y/R the shell adds

    (2r/R − 1) Σ amplitude × Re[(X+iY)^order exp(−i order angle)]

with each angle_deg measured from +x toward +y. Order zero is a radial
ramp. The standing beam uses a complex counter pair. For a focused case
replace beam with e.g. `{"power_W":0.001,"na":0.8,"basis":"radial","charge":1,"focus_nm":[25,-12,40]}`
and add pupil_radial and pupil_azimuth to both grids. Choose new SI limits
for that power scale. Increase all grid counts in the second run.

within_limits means that the observed shifts and flux discrepancies
satisfy the supplied absolute limits. Force and torque use the largest
component change. mode_l1_W sums absolute changes across scattered orders,
zero-padding the coarse tails. balance_W is the larger absolute difference
between net inward watts and internal absorption. unresolved reports failed
limits or a numerical failure. No convergence rate, sign certainty or bound
on untested modes follows. Record the input, output and installation commit.

安装后使用上面的两条命令读取说明并复算。复数材料参数为实部、虚部对，
谐波角从 +x 向 +y 为正。零阶为径向斜坡，聚焦光束需另设两级入瞳积分
参数并按功率重新选择误差预算。缺少依赖时返回 unsupported，未达标或
数值求解失败时返回 unresolved。within_limits 只表示两档变化量与通量差
均在输入的绝对限值内，不提供严格尾界。请保留输入、输出和版本。

## Interior probes / 任意内场采样

Supply probes_nm as an N×3 array relative to the sphere centre. The
electric result is the N×3 complex Cartesian field in incident amplitude
units. The shell_index callback must evaluate arbitrary arrays of
normalized points, including batches shaped (1,N,3). The core side is
used at R/2, and the interior limit at R. Outside points are rejected.
At a discontinuous internal interface interpret the normal electric
component on the stated side.

The core uses the regular radial expansion with the l=1 limit at the
origin. In the shell, interpolate the collocation polynomial for tangential
fields at each radius, then recover normal displacement by the radial
curl equation. Divide by the actual local permittivity. At the poles use
the limiting angular derivative for the azimuthal component. These are
point values. Averaging a cell near an interface requires separate volume
integration.

Run `python -I tests/shell_probe.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/shell_probe.py`.
[Fixed protocol](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8225165162).
The radial test includes both spins, the origin, axes, interface and
outer surface. The maximum absolute field difference from a separate
radial solution was below 4.6e−14. The benchmark compares both angular
materials at actual voxel sites. Field errors use volume-weighted L2,
loss errors use volume-weighted L1 of the local density difference.
The sampled increment goes from the continuous target to the projection
of reference fields onto discrete sites. The voxel increment then changes
only the fields at these sites. For matched radiation this replacement
is performed in both the perturbed and uniform states.

Reference field changes were below 9.58e−7 relative. All 24 cases met
both 0.5% local budgets. Field errors ranged from 0.286 to 0.471% and
loss errors from 0.160 to 0.376% rounded. Both absolute projections had
0/24 joint passes. Matched reference samples passed 9/12 for j=1 and
6/12 for j=3. Substituting solved fields reduced those counts to 7 and
4. On j=3, matched sampling and field changes reached 7.56e−32 and
8.32e−32 N m in magnitude. Opposing errors can dominate the residual.

用 probes_nm 输入球心相对坐标获得复电场 electric。半径一半处取内核侧，
球面取内部极限，轴上和原点使用解析极限。格点采样不能替代体积平均。
两类角扰动共 24 例的内场及局部吸收相对误差均低于 0.5%，但直接通量
联合通过 0/24。均匀背景差分后一次和三次扰动的连续参考采样分别通过
9/12、6/12，替换为体素内场后降为 7/12、4/12。

## Helical receivers / 螺旋相位接收

Use os_photonics.shell_ports.collect to resolve radiation into an ideal
free-space receiver sharing the input cone. For example, with index from
the first example above

```python
from os_photonics.shell_ports import collect
beam = dict(wavelength_nm=532, power_W=.001, na=.8, basis="radial",
            charge=1, focus_nm=[25, -12, 40], radial=12, azimuth=33)
particle = dict(radius_nm=142.08, core=1.5+.01j, shell_index=index,
                order=10, radial=14, polar=22, azimuth=45)
out = collect(beam=beam, particle=particle, charges=range(-4, 5),
              polar=18, azimuth=43)
rear = out["reverse"]
print(rear["hemisphere_W"], rear["collected_W"], rear["unprojected_W"])
print(.001*abs(rear["amplitudes"]["radial", 1])**2)
```

The forward angular field is the direct beam plus i F/λ. For reverse
reception evaluate i F(−u)/λ and use the complex conjugate of the
launch test field at u as receiver. At the antipode the θ basis remains
the same while the φ basis changes sign. Both polarization families and
all selected integer windings use the same focus. The amplitudes are
dimensionless. Multiply squared modulus by input watts. The unprojected
power is the in-cone remainder after subtracting all selected orthogonal
ports. It is sensitive to quadrature and excludes power outside the cone.
Increasing the winding range does not supply missing radial basis functions.

Run `python -I tests/shell_ports.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/shell_ports.py`.
[Fixed comparisons](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8225240367)
passed 9/9, including homogeneous Mie and a centred radial charge-one
control with third harmonic material. Threefold symmetry separates +1
from the −1 time-reversed mode. Its reverse amplitude magnitude was
3.62e−17 while rear-hemisphere power was 19.89 µW. Displacement breaks
that cancellation. Finite apertures and modal overlaps assume no loading.

分别输出前后半球功率、锥内功率和正交端口投影后的剩余功率。反向
接收采用入射模式的时间反演，复振幅模方乘入射瓦数才是端口功率。
整数绕数不能补齐径向模式。九组合成对照均达标，其中中心对准的三次
角扰动球壳在一次绕数径向照明下，后半球约 19.89 微瓦，但由于三重
对称性，时间反演匹配端口近零。偏心照明会破坏这种相消。

## Counterpropagating ports / 双向相干端口

Use the beam and particle dictionaries above. The second input reverses
every propagation direction and conjugates the vector field. The two
outputs are the time reverses of the two inputs in that order.

```python
from os_photonics.shell_pair import response, pair_waves
pair = response(beam=beam, particle=particle, polar=18, azimuth=43)
c = np.array([1, .7*np.exp(.63j)])/np.sqrt(1.49)
print(pair["S"]@c, pair["balance"], pair["reciprocity"])
print(beam["power_W"]*np.vdot(c, pair["absorption"]@c).real)
direct = solve(**particle, **pair_waves(beam, c))
print(direct["heat_W"])
```

For a unit input c, S maps complex amplitudes. In vacuum it swaps the
ports. The absorption matrix H integrates interior cross products weighted
by material loss. The uncollected matrix U integrates the residual angular
field after removing the two output projections. It includes both light
outside the cones and orthogonal modes inside them. The spectral norm of
I−S†S−H−U is balance. Reciprocity compares the two complex transmissions.
These integrals assume the material callback is deterministic. Vary grid
settings and inspect the smallest eigenvalues and gaps before inferring
an optimal coherent superposition.

Run `python -I tests/shell_pair.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/shell_pair.py`.
[Four synthetic cases](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8225292054)
passed refinement, reciprocity, balance and a separate coherent solve.
For the displaced j=1 example, minimum collected fraction is 0.828534
while the corresponding heat fraction is 0.014316, near the *minimum*
heat. The heat deficit relative to the optimum is 0.528%, inside the
fixed 1% tolerance. At centred j=3 the eigenvalue gaps were below 1e−15,
so the computed eigenvectors cannot select a unique drive.

第二个输入为第一个的时间反演。S 为两端口复振幅矩阵，吸收矩阵由体内
耗散积分得到，未收集功率矩阵由扣除两端口投影后的角谱积分得到。即使
两端口收集最少时的吸热与最大吸热相差不到 1%，它也可能接近最小吸热。
中心对准的三次角扰动例中本征值近似简并，无法据本征向量唯一选取驱动。

## Inferring heat with partial coherence / 部分相干下的吸热反演

Use os_photonics.port_state.bounds with observations, objective and
optional bisection steps. For a unit input (a,b) let the three coordinates
be |a|²−|b|², 2 Re(conj(a)b) and 2 Im(conj(a)b). Take ensemble averages
for mixed inputs. The physically possible vectors fill the unit ball.
Each observation is a dictionary with a four-entry coefficients array
(constant followed by three slopes), an absolute error allowance and an
interval. Supply the same fields except interval for the objective.
coefficients(matrix) converts a Hermitian 2×2 matrix to this convention.
An output analyzer with complex amplitude row r gives the matrix r†r.

Use a common input normalization for every row. The example uses fractions
of incident watts. Include calibration and matrix approximation errors in
the allowances. They independently expand each row. Shared drift across
observations can make this conservative. Incompatible measurements return
incompatible. For a bounded result, interval encloses the objective range
and each endpoint includes its remaining bisection gap and an approximate
state before the independent objective allowance. Feasibility inside the
unit ball uses rational projections onto linear constraints, with outward
conversion of endpoints. This covers the supplied coefficients and limits
only. No numerical field error is certified by these projections.

Run `python -I tests/port_state.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/port_state.py`.
[Four fixed synthetic states and samples](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225345580)
used 1 mW input, noiseless central values, ±1e−6 of input per observation
and 1e−9 operator allowances. The two output powers alone achieved a
1 nW width in 1/4. Adding normalized sums of the output amplitudes with
relative factors 1 and i passed 4/4. Every interval covered the separately
integrated eigenstate mixture. This assumes repeatable calibrated exposures.

两输入复振幅的归一化强度差和互相干实虚部组成单位球内的三维向量。
用同一状态解释各测量区间，按给定误差独立扩张，计算目标二次型范围。
示例的功率以入射功率为单位。仅两个输出功率时区间宽度目标通过 1/4，
增加两组相干合束读数后通过 4/4。全部覆盖独立本征态混合的吸热结果。
这是采用假设误差限的合成对照，未验证仪器标定精度。

### Shared count calibration / 共享计数标定

[Fixed design](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225396819).
Use one stable linear unsaturated detector with equal durations for dark, unit
reference and four successive projections of the same stationary ensemble.
For each Poisson mean interval [L,U], the uncertain power fraction p must
satisfy L t ≤ z+p ≤ U t, with t = 1/gain and z = dark/gain. Eliminate z by
pairing all lower and upper endpoints, then separate conflicting bounds on
t with rational half-spaces. Separated calibration ensures t > 0. Overlap of
the dark and reference intervals leaves calibration unresolved. The 95%
simultaneous guarantee concerns the six means in one fixed set, conditional
on the counting model. Matrix error budgets are assumptions.

合成计数固定 PCG64 种子 7521，两类壳层、两种混合态及三档标称增益。
暗场、单位参考和四个投影共用稳定线性探测器和曝光时长。六项泊松均值按单组
同时 95% 处理，不跨组承诺覆盖。以增益倒数和归一化暗场消元，标定区间重叠
时不判定。响应及目标矩阵误差各假设为 1e−9。共享或逐投影放松同一标定区间，
各 12/12 覆盖直接积分的本征态加权吸热且宽度均低于 1 nW。无实测验证。

Both shared and relaxed calibrations covered the eigenstate heat replay
within the 1 nW width target in 12/12 synthetic sets each. Maximum shared
widths were 0.103, 0.0121 and 0.00301 nW (rounded upward) at nominal
10⁸, 10¹⁰ and 10¹². These examples do not establish empirical coverage.

```sh
python -I tests/port_counts.py
python benchmarks/port_counts.py
python benchmarks/port_counts.py --export | python -I -m os_photonics.port_counts
```

## Index contrast series / 折射率扰动展开

Pass `expansion=3` to `vector_shell.solve` to retain through cubic order.
For a shell n(s)=core+s(shell_index−core) at dimensionless s=1, the
solver convolves earlier tangential states with coefficients of n² and
1/n². Only the uniform term includes incident radiation. U_terms_nm and
V_terms_nm contain complex outgoing amplitudes by degree from zero,
in the mode order of radiation. To evaluate at another real s multiply
row j by s^j and add **before** forming intensities. Check passivity and
the convergence range again at the new s.

This optional path accepts integers 1–8 and requires |n/core−1|<1 on
the shell grid. That condition concerns the local reciprocal series.
It cannot guarantee field convergence. iterations is zero, relative_change
is None and last_term_relative reports the last state norm divided by the
summed state norm (unit denominator for zero). The radial electric component
uses the actual permittivity with the approximate magnetic state. Heat and
far-field balance can differ. Refine the spatial grid and expansion
separately and compare with full iteration.

Run `python -I tests/shell_series.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/shell_series.py`.
In the [registered synthetic study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8225680351)
both radial first-order predictions missed the independent ODE power
target. Both second- and third-order predictions met all flux criteria.
Second order still showed up to 1.15e−17 W heat imbalance, above the
1e−18 W reference check. For six angular cases all three truncations
met the flux criteria against the full solver. The first-order heat gap
reached 1.79e−17 W. The angular comparison shares its discretization
with the reference and does not validate voxel fields.

可指定 expansion=1 至 8，按折射率差展开切向场。返回各阶复振幅，改变
扰动系数时需先逐阶缩放并相干叠加。局部倒数级数条件和末项相对范数
均不能证明全场收敛。径向电场使用实际介电常数与截断磁场，须另查热平衡。
径向合成例一阶均未通过独立常微分方程对照，二阶通量通过但吸热差仍超
参考限。六项角向例与同网格完整迭代的通量比较均通过，不改变体素结论。

## Detector baseline drift / 跨帧基线漂移

For a common gain, port_counts.infer accepts a list `drift` of signed
coefficients in full-scale fractions, one per signal. The two calibration
frames have zero drift. For a stationary optical state q and one unknown
ξ in [−1,1], a signal mean in counts is

    dark + gain × (a + u·q + drift[i] ξ + row_error)

Use a fixed acquisition schedule. Include independent response errors
in each signal's error bound. This models additive electronics or
background shifts in the total count mean, with a fixed optical gain.
Provide a physically justified coefficient pattern. Separate nonnegative
bounds on the background component are not imposed. Eliminate the dark
offset and compare the active reciprocal gain bounds at a trial ξ. Each
conflict narrows ξ by a linear constraint or excludes the trial state.
Only the optical coordinates are subject to the unit ball.

Run `python benchmarks/port_drift.py`. Each request can be sent to
`python -I -m os_photonics.port_counts`.
[Registered synthetic experiment](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225764111).
At 1 mW, both common and independent allowances covered all 12 direct
heat replays within the 1 nW width goal. At nominal 10¹² the maximum
widths were 0.00470 and 0.0418 nW, rounded up. Ignoring drift passed
four low-count sets and was incompatible in the other eight. The
95% simultaneous mean intervals apply to each six-count set separately.

drift 为每个信号帧的有符号满量程系数，乘同一未知数 ξ，暗场和单位
标定帧不漂移。光态、增益与曝光时长固定。独立响应误差计入各行误差限。
只约束总计数均值，不单独约束背景项非负。合成例共同和独立漂移界均
12/12 覆盖且达到宽度要求，高计数时共同约束更窄。忽略漂移在最低档
四例仍相容，另八例不相容。未校验真实探测器。

## Spatial readout at fixed absorption / 同总吸热下的空间读出

Set `local_heat=True` in shell_pair.response. For each point p in nm
the returned local_heat["fraction"] contains a dimensionless 2×2
Hermitian matrix H(p) including the volume quadrature weight. A unit
input column v deposits P v†H(p)v watts at this point for P incident
watts. Keep the complex interference terms. Sum before dividing by
a volume if a thermal cell needs a density.

`equal_heat.extremes(local_heat=..., kernel=...)` accepts a callable on
the entire point array returning one real number per point. For a
thermal Green function in K/W it returns a temperature interval in
K per incident watt. Fix total absorption to half the trace of ΣH.
On the pure input sphere this cuts a great circle unless all states
give equal absorption. Project the kernel-weighted observable's three
polarization coefficients onto the plane of that circle. Opposite
endpoints give the extremal state columns in ascending order.
Inspect heat_anisotropy, the half splitting of the heat eigenvalues.
A barely resolved splitting can change the plane under refinement.

Run `python -I tests/equal_heat.py`. For the
[synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225890421)
use `PYTHONPATH=/path/to/os-physics python examples/equal_heat.py`
with [Physics 3de26b4](https://github.com/JunLin615/os-physics/tree/3de26b4df32de5cc83061507dbe927d3f056a5c9).
The cold face at distance z from a source gives a mean temperature
kernel (Lz−z²/2)/(K L³) for a cube of side L and uniform conductivity K
with all other faces insulated. The two 1 mW inputs each deposit about
14.35 µW. Across both shell profiles, the maximum mean rise difference
is about 0.469 K for z cooling and 0.068 K for x cooling, optimizing
the input pair separately. Direct field replay agrees to 1e−7 relative.
On the 4³ grid all eight individual rises pass 1% overall but fail
mapping and thermal discretization separately. The x differences miss
by 5.13–5.17%. Both 8³ and 12³ pass all three checks, including differences.
The beam quadrature is fixed. This is a linear continuum illustration.

开启 local_heat 可取得含体积权重的逐点吸热矩阵，单位输入下的二次型
为吸热份额。固定总吸热为矩阵和半迹，把实读出核对应的三维向量投到
同热平面，求两端纯态。若吸热矩阵近简并，平面方向可能不稳定。
两种合成剖面均有同总吸热而平均温升差约 0.469 K 的状态对。4³ 八项
绝对温升总误差都过 1% 限，映射和热离散却分别失败，横向温差误差还
超过 5%。8³ 与 12³ 各项通过。未计算材料随温度变化的反馈。

## Joint temperature and count observations / 温升与计数共同约束

Pass optional `observations` to port_counts.infer using the absolute
interval format of port_state.bounds. Each calibrated row restricts
the **same** optical state as the raw counts. Its coefficients, interval
and error are all in that row's units. The detector gain and baseline
do not act on these additional rows. Their error limits are external
assumptions. Any statistical risks in constructing them need separate
accounting. Reusing optical data as an independent measurement can
overstate precision.

Run `python benchmarks/spatial_counts.py` and
`python benchmarks/spatial_replay.py` for the
[count study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225950949)
and [temperature windows](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226016827).
Each JSON line contains a request for the installed port_counts module.
The first experiment uses the mean rise in K as objective. The second
uses absorbed fraction, subsequently multiplied by 1 mW. Both reuse
the fixed six-count risk allocation even for a subset of detectors.

For 24 synthetic states and count levels, the two direct channels cover
all rises but meet 0.01 K width in only 12. They separate 6/12 pairs.
With both coherent combinations, common drift or independent drift
bounds give 24/24 and separate all 12 pairs. These are separate 95%
count families per state, without a joint guarantee across states.

With direct channels and a ±0.002 K interval around the correct rise,
all 24 heat intervals cover but none meets 1 nW width. Substituting
the opposite equal-heat state's rise is incompatible for all 12 z cases
and feasible for all 12 x cases. One feasible wrong window misses the
true heat (j=3, x, upper endpoint, nominal 10¹²). Requiring both
disjoint windows on one common state is incompatible throughout.

可用 observations 增加独立标定的线性区间，单位随该行，须与计数共用
同一入射态，置信风险另计。直接双通道温升宽度仅 12/24 达标，加入
两个合束读数后 24/24 达标。直接双通道加正确温升窗口虽全部覆盖吸热，
却无一达到 1 nW 宽度。换用同热另一端的温升，z 全部不相容，x 全部
相容，其中一例漏掉实际热量。两窗口同时要求则无共同解。均为合成试验。

## Endpoint replay / 端点回放

Pass `witness=True` to port_counts.infer for one calibration per feasible
endpoint state. Use lower or upper, then calibrations. In the shared
model a single record covers dark, full, then signals in order. The
relaxation returns one record per signal, each with dark, full and
that signal. gain is counts per unit fraction, dark and means are counts,
errors are additive response fractions and xi is the common drift
coefficient (null without drift). For each signal check

    (mean − dark)/gain = a + u·state + drift[i] xi + error

These are feasible examples evaluated internally with rational arithmetic.
Output numbers are rounded for JSON. The bisection bound may extend
beyond the witness by the reported gap and outward rounding. Neither
endpoint identifies a unique calibration.

Run `python benchmarks/spatial_choice.py` for
[one extra reading](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226061914).
Hold the two direct channels and one absolute temperature window fixed.
Reuse the six-frame count risk and the scheduled drift coefficients,
including the original fourth signal time when omitting the third.
The extra cold-face calculation assumes repeatable illumination without
temperature feedback. It is a second boundary condition on the same
optical state.

| Extra reading | Correct window covered | Width ≤1 nW | Wrong window feasible |
|---|---:|---:|---:|
| Other cold face | 24/24 | 0/24 | 8/24 |
| Normalized sum | 24/24 | 6/24 | 0/24 |
| Normalized sum with i | 24/24 | 24/24 | 0/24 |

All eight compatible wrong windows occur for x cooling. None of their
inferred intervals contains the original heat. For the correct window
the quadrature combination gives widths at most 0.287 nW. This comparison
uses ideal coherent receivers and stipulated calibration limits.

打开 witness 可复算上下端点的增益、暗场、计数均值、响应误差及共同漂移。
内部有理数可行点转为 JSON 后会舍入。直接双通道加温升窗口后，再加
正交冷面读出、同相合束、相差 90° 合束，宽度达标数依次为 0、6、24，
各 24 例。正交冷面仍允许八个误用另一端温升的案例，均漏掉原热量。
合成试验假设光态可重复且无热反馈。

## Coherent analyzer alignment / 相干分析器偏差

Use `combiner.allowance(scattering=S, analyzer=v, angle_rad=cap)`
for a unit **row** v. The detected fraction for a normalized two-port
column x is |v S x|². Cap the ray distance acos(|v v₀†|). This allows
both relative phase and amplitude changes and ignores global phase.
It does not include throughput or downstream gain changes. Add error
to the independent signal allowance. This relaxes a fixed but unknown
analyzer into one state-independent interval.

With w perpendicular to v₀, p=v₀ S, q=w S and s=sin(t), the worst
half-trace magnitude of the power-matrix difference at angle t is
u=|‖q‖²−‖p‖²| s²/2 + |p†q| s cos(t). The determinant is
−|det S|² s². Thus maximize u+sqrt(u²+|det S|² s²), checking for an
interior maximum. row attains the numerical extremum. generic uses
‖S‖² sin(cap). Floating guards are not interval arithmetic.

Run `python -I tests/combiner.py` and
`python benchmarks/combiner_margin.py`.
The [registered study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226167525)
retains nominal synthetic counts while varying the assumed alignment
budget. Both bounds pass all 24 correct windows at each of 0.001°, 0.01°
and 0.1° and exclude all swapped windows. Peak heat widths under the
tighter model are 0.290, 0.316 and 0.575 nW rounded up. The improvement
over the generic bound is small for these specific matrices. Each
computed maximum was checked against 65 radii and 1024 phases.

以归一复行向量的夹角同时限制相对幅相误差，忽略整体相位。返回极值
方向和通用谱范数界。三档角误差预算均覆盖正确窗口且排除错用另一端
温升的情形。本次保持合成数据的真实失调为零，只考察误差预算余量。
不含额外透过率损耗和增益漂移。

## Rotate and rescale a contrast series / 旋转与缩放

For circular standing waves, call
`vector_shell.replay(series=out["series"], scale=s, angle_deg=angle)`
on a solution with expansion enabled. The new profile is
N+s(n(R⁻¹p)−N) for an active rotation R about +z and core index N.
For a fixed incident spin σ, multiply each outgoing mode m by
exp[−i(m−σ)angle] with angle converted to radians. Evaluate the
boundary state polynomial before computing interference, power,
force and torque. No new interior solve is required. The returned
net_W is an exterior flux. There is no independent local heat field
in this replay. Arbitrary coherent illumination lacks the single
incident angular order required here. Check passivity and contrast
range on the rotated profile before reuse.

Run `python -I tests/shell_series.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/shell_rotation.py`.
[Registered four cases](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8226260236).
The fourth-degree series at .003 and 17° reproduced the full shell
solution for both winding signs at .004, −36° and .007, 83° within
the prescribed limits. Relative errors across the first three signed
sidebands stayed below 3.35e−8. Net versus directly integrated heat
differed by less than 6.31e−26 W. The exterior stress integral and
rigid rotation checks passed. The two optical paths share a basis.
These results do not establish accuracy at intermediate contrasts.

圆偏振驻波可对展开结果绕 +z 主动旋转并按实数缩放折射率差。先重建
边界复场，再计算干涉和通量。仅返回外场净功率，不提供独立体热源。
两种角谐波方向共四例通过完整重求、应力积分与刚体旋转比较。对其他
剖面、缩放范围和中间工况仍需另行验证。

## Independent table reader / 独立响应表接收器

```sh
python benchmarks/shell_table_check.py --export > shell-request.json
python -I -S os_photonics/shell_table.py < shell-request.json
python -I tests/shell_table.py
python benchmarks/shell_table_check.py
```

Use a fresh output path. The second command needs only shell_table.py
and standard Python. Keep the complete table with its provenance.
The exporter takes the circular-pair series from vector_shell.solve,
a positive nominal perturbation d, a source description and an explicit
list of supported contrasts. The optical model and its passivity are
the producer's responsibility. Only change the request contrast and
angle_deg. An unlisted contrast returns uncovered. Rotation is relative
to the reference profile, positive about +z. A computed response need
not be validated. The example table includes checks only for the listed
absolute angles and contrasts. Save the checkout commit alongside it.

The table contains complex U,V coefficients in nm by polynomial degree,
angular degree l=1…order, then m=−l…l, each complex number as a pair.
The reader computes power and angular momentum using adjacent m products.
Linear extinction and the first angular moment of scattered power are
stored as polynomials in d/nominal. removed_W rows are total extinction,
signed axial extinction and three angular momentum components scaled by
optical angular frequency. first_W rows are x,y,z momentum flux times
light speed. Read net_W as an exterior balance.

The [27 synthetic checks](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8226338872)
passed both same-series and direct shell comparisons. Net power differed
from independently integrated absorption by at most 1.02e−25 W rounded up.
This covers two winding signs and mixed profile A at three specified
contrasts and three orientations. The same basis is used for the
reference. No accuracy bound is inferred between checked orientations.

导出后只需标准 Python 和单个接收文件。仅修改请求顶层的 contrast 与
angle_deg，后者相对表内参考方向。超出列举扰动范围会返回 uncovered，
其他角度可计算但未必验证。表内复角模与通量多项式保留偏振和角动量
干涉。三种合成剖面、三个方向和三个扰动共 27 例通过，净功率并非
独立的局部热源。保存表和对应提交以便复算。

## Varying gain across frames / 逐帧增益变化

See [independent count groups](port_groups.md) for separate detector calibrations with correlated multiplicative drift. 多组探测器可分别标定并共用乘性漂移参数。

With shared calibration pass gain_slopes to port_counts.infer. For each
signal, multiply the nominal fraction by (1+c η) before adding the
baseline drift and independent error. Supply one signed slope c per
signal with |c|<1. Both calibration frames use zero slopes. The input
state stays fixed. The unknown η lies in [−1,1].

The positive integer segments partitions that domain equally. Inside
each segment, relax the multiplier independently for every row. For
nonnegative nominal fractions this means using the lower and upper
gain endpoints in the appropriate count inequalities. A conservative
additional allowance covers nominal forms that can become negative.
Active segment indices start at zero. One segment permits independent
variation over the entire interval. The optical state is common to
all rows even in this relaxation. The status outer_bound means an
enclosure only. Endpoint states and surviving segments need not realize
one true η. Calibration witnesses are disabled for this path. steps
controls objective bisection (default 48) and the endpoint gap concerns
only the relaxed problem.

Run `python benchmarks/port_gain.py` for
[synthetic gain changes](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226432862).
The true slope replay and all three relaxations covered 24/24 direct
heat readings within 1 nW. Peak widths for 1, 4 and 16 segments were
0.457, 0.418 and 0.385 nW rounded up with 24 bisections. Ignoring gain
changes left 14/24 cases incompatible. Each six-count design retains
its own 95% simultaneous intervals.

gain_slopes 令每行标称信号乘 1+cη，再加基线漂移与独立误差。将共同
未知参数等分后，在每段内放松成逐行独立乘数。outer_bound 仅为外包，
剩余段和端点光态都不能证明存在真正共同增益。1、4、16 段均覆盖
24/24 且达到宽度要求，忽略增益变化则 14/24 不相容。

### 共同增益可行点 / Feasible common gains

在 `gain_slopes` 下用 `midpoints=True` 逐段固定中点，按同一增益和漂移严格求解。
外包仍为 `outer_bound`。若中点无解，子结果为 `unresolved`，不能据此排除整段。
`python benchmarks/gain_witness.py` 回代 16 段、24 组合成计数的两端见证，
24/24 保留真实增益所在段且两侧间距均 ≤0.05 nW，最大 0.013841 nW。

With gain slopes, the optional midpoint search uses exact rational constraints
before rounding each witness for JSON. The nested `midpoints.gaps` bound the
remaining distances to the outer endpoints in objective units including the
objective error. Feasibility at sampled gains does not certify whole segments.
See #7 comment 8226567203 for the fixed synthetic replay.

### Probe coefficients / 探针级数

With both `probes_nm` and `expansion=L`, `electric_terms[j,i,:]`
is the Cartesian E coefficient of s^j at probe i for
n(s) = core + s (shell_index − core), j = 0,…,L. The incident
amplitude and phase are unchanged. Divide by d^j to obtain coefficients
in physical step d when shell_index = core + d g. The shell radial
component convolves the displacement coefficients with the Taylor
series of 1/n(s)². Its finite sum can differ from `electric`, which
divides the truncated displacement by the actual permittivity.
The reciprocal expansion requires |n−core| < |core| at shell probes
and integration nodes. Check multiple orders and grids separately.

同时提供探针和展开阶数时，electric_terms 按零阶至 L 阶、探针序号和
笛卡尔分量排列。每阶已包含实际折射率差的对应次幂。壳内径向电场按
介电常数倒数逐阶卷积，有限项之和与直接除以实际介电常数的 electric
可能有截断差。壳内探针与积分点均需满足上述收敛半径条件。
用 `python tests/shell_probe.py` 复算合成复斜坡缩放与直接求解对照。

### Third winding mode / 第三允许模

After installation, run `OPENBLAS_NUM_THREADS=1 python benchmarks/third_mode.py`.
The synthetic study uses the same +z circular drive, +i counter, vacuum
wavelength 532 nm and unit forward amplitude as voxel_signed. At the
22 ascending Gauss cosines, ref_nm and residual_nm give complex θ, φ
Fourier coefficients as real/imaginary pairs. Residual means prediction
minus reference. Multiply squared norms by 2π times the Gauss weights
and 10⁻¹⁵ W/nm² for 1000 W/m². overlap is the complex projection onto
the reference divided by its squared norm.

For n=N+dg with a single winding, the third allowed mode has m=1±3.
The third polarization source relative to the uniform sphere is
2Ng E₂ + g² E₁. Integrate its unconjugated product with the reverse
unit analyzer field times k²/(4π), then multiply by d³. The reverse
field uses a separate radial ODE. The continuum integral uses azimuth
zero for the outgoing direction by rotational symmetry. The site rule
projects the analyzer on the requested mode explicitly. Vary the ODE
order 10→12, outgoing Fourier count 17→21 for sites, spherical volume
rule (8,10,17)→(10,12,21), and shell order 8→10. The full boundary
solution shares the shell formulation with the probe coefficients.
These are numerical substitutions, with no independent experimental data.

| 36 synthetic rows | complex L2 ≤5% | power ≤5% |
|---|---:|---:|
| raw / matched / linear | 6 / 6 / 0 | 6 / 6 / 0 |
| direct voxel third moments | 18 | 18 |
| reverse analyzer at sites | 18 | 20 |
| reverse + continuous E₁ | 18 | 24 |
| reverse + continuous E₂ | 34 | 36 |
| reverse + both | 34 | 36 |
| both + spherical integration | 36 | 36 |

参考复振幅取完整壳解，表中按球面积分的复场相对误差与功率相对误差
分别判定。两级参考和替换积分的变化均小于参考范数的 0.5%。
原始、均匀匹配和线性基线只检查所列第三模。固定体素位置与体积，
二阶场替换明显改善结果，但 [001] 六格正向两例替换两阶场后复场
仍差约 7.32%，功率只差约 1.89%。分壳积分复用相同连续物理输入，
不同方向与格数并非独立重复。此对照未修正原体素模型、力或力矩。

### Fixed-site integration weights / 固定点积分权重

`os_photonics.shell_weights.adjust` accepts grid-frame points_nm,
volumes_nm3, radius_nm, degrees, power, cap and optional penalty.
Use a reflection and permutation symmetric sphere rule. Points with
identical sorted absolute unit coordinates rounded to 12 decimals
share one factor between zero and cap. For u = x/R the moment target
is the unit-ball integral of each monomial times max(0,2|u|−1)^power.
The angular average follows the even double factorial formula. Expand
(1+t)^(degree+2) after substituting t=2|u|−1 for the radial integral.
Minimize the sum of squared relative residuals averaged over permutations
before squaring, plus penalty² times the squared distance of the factors
from unity. Inspect relative_residual over individual even monomials.
Odd components assume symmetry. Zero weights can occur. Total volume
and moments outside this family are unconstrained.

Run `python -I tests/shell_weights.py` for tensor Gauss checks and
`OPENBLAS_NUM_THREADS=1 python benchmarks/third_weights.py` for the
same 36 synthetic inputs as third_mode. With cap 3, the results below
count complex and power passes separately at 5% after reciprocal readout.

| power / degrees | voxel fields, complex / power | continuous fields, complex / power |
|---|---:|---:|
| unchanged | 18 / 20 | 34 / 36 |
| 1 / 6 | 18 / 22 | 32 / 36 |
| 1 / 6,8 | 14 / 12 | 26 / 14 |
| 3 / 6 | 18 / 24 | 28 / 20 |
| 3 / 6,8 | 10 / 14 | 6 / 8 |

用立方对称轨道调整读出体积，保持原求解场。六次矩最大相对残差
1.34×10⁻¹²，仍不能纠正相位误差。正向 [001] 六格连续两阶场的
复误差从 7.32% 增至三次斜坡六次矩的 11.22%。加入八次矩后，
三次斜坡在六至八格均触及倍率上限，最大矩残差 3.83%。这些权重
不能作为通用体积或吸热权重。原始、匹配、线性与直接三阶结果同上。

### Meridian probes for a single winding / 单向谐波的子午面读出

Use `os_photonics.shell_meridian` with an unperturbed uniform sphere
and an index change g(r,θ) exp(i j φ) confined to its outer half in
radius. Use a circular incident pair of common lab spin σ and axial
directions. The kth source has angular mode m=σ+kj. Its Cartesian
components away from φ=0 must rotate with the basis as well as acquire
the phase exp(i m φ). A mixture of windings needs separate components.

1. Call `points, weights = grid(radius_nm, radial, polar)`.
   Pass points as probes_nm in vector_shell.solve with expansion=L,
   shell_index returning the full perturbed index at **all** azimuths.
2. Build `receiver(points_nm=points, weights_nm3=weights, radius_nm=...,
   wavelength_nm=..., core=..., cosines=..., azimuth=..., order=...)`.
   This kernel includes volume and k²/(4π), for the same uniform core
   index and vacuum wavelength. Reuse it only at those settings. Its
   complex array stores two polarizations × outgoing nodes × azimuths
   × probe count × three Cartesian components. Keep order within
   graded_interior limits and refine all quadratures.
3. Call `readout(kernel=..., core=..., spin=..., winding=j,
   delta_index=..., electric_terms=result["electric_terms"][:L])`.
   Supply the index change on the meridian, including its step size.
   Get signed modes and coefficients (degree 1 through L, outgoing
   node, θ/φ) in nm. Each includes its step power. A minimum azimuth
   sample check alone cannot establish convergence.

Run `python -I tests/shell_meridian.py` for a full volume derivative
comparison and `OPENBLAS_NUM_THREADS=1 python benchmarks/shell_meridian.py`
for synthetic signed windings ±1 and ±2, spins ±1 and two step sizes.
The 120 fine meridian probes replace 2520 shell probes of a 10×12×21
full volume rule. Reverse analyzer fields still sample full azimuth.
The shell solver keeps its own full angular discretization.

合成算例按同一组级数系数缩放至 .003、.006，不是两次独立求解。
逐阶复场和功率各 16/16 在 5% 内。最大粗细相对变化 0.13442%，
细网格与边界级数的复场相对差最大 2.73×10⁻⁷，另在 0.713 弧度
直接求内场复核旋转，最大相对差 1.24×10⁻¹³。正向内场与边界级数
共享同一矢量壳求解，反向场另用径向常微分方程。仅限单向角谐波，
未改变上面的体素误差与验收结果。

### Asynchronous temperature windows / 异步温度曝光窗

`os_photonics.heat_tone.kernels` takes depth_m from the clamped
temperature face, thickness_m L, constant area_m2 A, conductivity_W_mK k,
capacity_J_m3K C and frequency_Hz f. All remaining faces are insulated.
Multiply the two rows by integrated point powers in watts to get the
volume mean and insulated face mean rises in kelvin. Use DC powers
at f=0 and complex modulation amplitudes for exp(+i2πft) at f>0.
This slow thermal convention is independent of the optical carrier.

Averaging across the section reduces the diffusion equation to one
dimension. For q²=i2πfC/k, the adjoint volume-average kernel is
[1−cosh(q(L−z))/cosh(qL)]/(q²kAL). The face response is
sinh(qz)/(qkA cosh(qL)). The implementation uses decaying exponential
differences. Only the thermal depth matters for these two averages.

Run `python -I tests/heat_tone.py` for independent sine modes and
`PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=/path/to/os-physics python examples/heat_tone.py`
with [Physics ac40786](https://github.com/JunLin615/os-physics/tree/ac4078612628a9ad9d394788f79d698860fee5f6).
Synthetic equal-heat states use the same optical inputs as equal_heat,
a 50% intensity modulation, C=2×10⁶ J/(m³ K) and 2πfCL²/k=1,10,100.
The finite-volume control transfers both watts and depth moment.
Physics fin_tones uses the span and bead input slots for two mathematical
channels, the mean and face respectively, without a sensor model.
The input windows have known lengths, independent shifts within 10⁻⁴
period and reading errors within 10 µK. Each ratio disk is an outer
bound. Overlap does not establish indistinguishability.

以定温面为深度原点，输入逐点积分瓦数。两种温度均值及两态温差
分别与 128 和 512 格独立有限体积比较，各 72/72 满足 1%，最大
相对差分别为 0.152% 和 0.00946%。异步窗独立积分产生合成读数，
体平均与背面平均温升复比覆盖 24/24，圆盘分离 10/12。沿 x 轴的
两例最低频仍重叠。整周期曝光 24/24 未决。未验证实际带宽、材料
频率适用性、热化时间或仪器响应。

### Joint timing witnesses / 逐帧定时相容性

Use `os_photonics.heat_windows.infer` for fixed-duration averages of
DC + Re[M Z exp(i2πft)]. Supply frequency_Hz, channels, real and imag
intervals for one common complex M, and a positive box budget. Each
channel has a separate unknown DC, phasor_K=[Re Z,Im Z], and frames
[start_s,end_s,mean_K,error_K,shift_s]. A frame can move both ends
together by any offset within ±shift_s, independently of other frames.
Reading errors are independent bounded allowances.

The sinc-weighted tone attains extrema at endpoints or stationary phases.
Intersect the resulting DC intervals after expanding by each tone's
magnitude times the multiplier box radius. An empty intersection
rejects that box. At the center, require strict slack and recover timing
shifts by bisection. Inspect witnessed shifts and residuals or the
unresolved pending count. Only exhaustion by exclusion gives incompatible.
The 128-ulp margin is numerical padding, without directed rounding.
Use local timestamps near the phase origin. Very large cycle counts,
uncertain durations and model errors are outside this check.

Run `python -I tests/heat_windows.py` and `python examples/heat_windows.py`
with the same Physics checkout as heat_tone. The example independently
reintegrates every recovered exposure by 18-point Gauss quadrature.

沿上节合成输入，倍率实部 [0.95,1.05]、虚部 [−0.05,0.05]，每个
通道有独立未知直流量。正确候选 24/24 找到逐帧证据，调换候选
24/24 排除，最多访问 37 个盒。固定倍率为 1 时各 24/24。整周期
盲窗两类候选各 24/24 相容。直接使用帧数据可区分本例的两个低频
候选，原复比圆盘仍有重叠。没有证明连续状态可辨识或测量可行。

### Two winding amplitudes / 两种角谐波独立调幅

Use `os_photonics.shell_windings.response(series=series,
windings=(1,-2), weights=(.5-.5j,1+.3j), degree=4, angle_deg=0.)`
for a circular-pair series built with the sum of two signed index
perturbations. A profile with winding j has the form g(r,θ) exp(i j φ).
Include the nominal amplitude in g. Each complex weight multiplies
one nominal profile. Keep the drive, core and both profile shapes fixed.
Check passivity over the whole shell after changing weights. A real
cosine contains two windings. More than two distinct windings or
two independently varied profiles with the same j are unsupported.

At total degree k, a product with i factors from winding a and k−i
from winding b has m=spin+i a+(k−i)b. For a≠b these two indices
determine i uniquely. The boundary coefficient already sums all paths
with that monomial. `separate` multiplies it by x^i y^(k−i) and returns
a new series. response also recomputes fluxes and optional active rotation.
Azimuth count must exceed twice the angular order plus degree times
the largest absolute winding. This guard does not test convergence,
verify the assumed windings or certify small modes against roundoff.

Run `python -I tests/shell_windings.py` for negative spin with rotation,
and `OPENBLAS_NUM_THREADS=1 python benchmarks/counter_winding.py`.
Direct iteration and replay share the vector shell discretization.

合成双谐波按总阶和角模索引区分两个复权重。三对绕数分别为
(1,−1)、(1,−2)、(1,0)，每对检验四组独立权重。共同倍率、线性、
四阶、六阶联合通过 0、3、11、11 /12。纯径向一例非载波功率
不足以计算相对误差，四法均保留未决。输入非零且非径向的两侧
各查前三个角偏移，重复模式只计一次，复系数分别通过 27、17、
51、51 /51。最大参考变化 9.66×10⁻⁵。保持原体素误差结论。

### Installed mode checks / 安装后的逐模复场检查

Add an optional list `mode_limits` to shell_study.compare or the
installed shell_study JSON. Use distinct signed mode numbers present
at both resolutions. For example, inspect m=0 in the installed example.

```python
from os_photonics.utilities import guide
from os_photonics.shell_study import compare
case = guide("shell_study")["example"]
report = compare(**case, mode_limits=[dict(
    m=0, min_power_W=1e-36, relative_field=.005, relative_power=.005)])
print(report["status"], report.get("mode_checks"))
```

Each mode_checks row lists degrees l from max(1,|m|) to the fine order.
coarse_nm and fine_nm are complex U,V coefficients in that order,
each as [real,imaginary], with missing high degrees padded by zero.
Both powers must exceed the specified floor. Otherwise the relative
changes are null and the study is unresolved. Above the floor,
relative_field uses the Euclidean norm of the complex difference
divided by the fine norm. relative_power uses the absolute power
difference divided by fine power. Inspect passed and the joint failed
list. Numerical refinement does not establish absolute accuracy.

Run `python -I tests/shell_study.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/shell_modes.py`.
Each request can also run through `python -I -m os_photonics.shell_study`.

合成单向扰动的两档幅度与两种符号，前三允许模各查复场与功率变化。
阶数 8→10 逐模 12/12、整体 4/4 通过。阶数 4→10 逐模 8/12、
整体 0/4，正向两档 m=3 和 m=4 均超出复场 0.5% 门槛。
m=4 的复场变化约 6.65%，功率变化约 1.11%。同功率反相和零信号
单测另列。判据由调用方给定，不能代替空间精度或实测校验。

### Can a single mode resolve the difference? / 单模计数能否区分模型

Run the following with the same checkout and installation.

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/third_mode.py | python benchmarks/mode_counts.py
python -I tests/mode_counts.py
```

`os_photonics.mode_counts.compare` takes two field predictions as
field=A and difference=B−A, complex orthonormal channel amplitudes
in √W. Use a common phase origin. Supply wavelength_nm, efficiency,
reference_W, known dark_s per counter, seconds and target_error.
Compare an unresolved total power detector and an ideal balanced
pair on the normalized difference mode with a real reference in
that basis. This receiver assumes advance knowledge of both hypotheses.
Use fixed exposure, independent Poisson noise and equal prior odds.

For rates λᵢ, μᵢ and time t, D=t Σ(√λᵢ−√μᵢ)². Summing the geometric
mean of the two Poisson masses gives affinity ρ=exp(−D/2). Summing
the lesser mass gives twice the optimal error, hence an upper bound
ρ/2. Applying Cauchy-Schwarz to the sum of absolute differences of
masses, factored into sums and differences of square roots, gives
the lower bound (1−√(1−ρ²))/2. Invert these bounds for necessary
and sufficient times. Null time means identical rates. Equal dark
rates only decrease D. By the reverse triangle inequality a common
coherent reference cancels from the amplitude difference bound.
Passive linear mixing cannot increase the squared difference norm,
so D ≤ t QE λ ||B−A||²/(hc) with wavelength λ in metres.
minimum_s uses this ceiling. It gives no guarantee of success.

The synthetic benchmark integrates m=−2 or +4 alone over the full
sphere at 532 nm, 1000 W/m², unit efficiency and zero dark counts.
The balanced reference has 100 times the nominal single-mode power.
Three alternatives per input use direct third moments, reverse
readout and both continuous field substitutions at sites. All 108
comparisons exclude 5% error after one day and after 365 days.
The smallest necessary time is about 769 years. Even the lowest
one-year risk floor exceeds 0.476. The comparison excludes all
other angular modes and has no measured receiver data.

此处以参考复场与预测差场为两种已知假设的输入。每个模式的复振幅
先乘球面积分权重及照度换算因子的平方根。泊松计数、等先验与被动
线性混合下，即使有共同相干参考，第三模单独测量一年仍无法达到
5% 二元判错率。必要时长不是建议曝光时间，也不能用于其他模态、
更强照明或非泊松光源。原空间误差不因难以观测而改判。

### Nulling a uniform sphere / 消去均匀球响应

Use `os_photonics.dark_port.design(target=..., reject=...)` with
orthonormal complex amplitudes in √W and one rejection vector per row.
This normalizes the projection of the target onto the orthogonal
complement of the rejected span. An unresolved basis or projected
target raises ArithmeticError. Compute coupling with np.vdot(mode,field).
Use powers for direct power intervals (mode=None collects total power)
or balanced for a 50:50 pair with a positive real reference. gain_error
bounds a complex field gain about unity. An additive field error has
norm at most field_error times the input norm. reference_error acts
on the reference amplitude. The two output power intervals relax
shared errors independently.

threshold computes the equal-prior Poisson error at the closest means
of two disjoint intervals, using the count likelihood crossing.
difference_test uses independent detectors and a fixed midpoint
threshold on plus counts minus minus counts. A larger plus mean or
smaller minus mean shifts the difference to larger values by Poisson
addition. Evaluate the two adverse corners with Skellam tails.
Overlap gives the fallback guessing risk 0.5. This outer test can
miss information retained by the actual joint calibration.

Run `python -I tests/dark_port.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/dark_port.py`.
The synthetic radial ODE comparison uses x polarization, +i counter,
1000 W/m², full azimuth and 0–30, 30–60, 60–120 and 120–180° bands.
For each meridional or azimuthal field, the squared angular projection
integrates to π over azimuth. Compare the uniform host to a +.001
half-core ramp with the 17/32 offset. Reject the nominal uniform
response alone or together with its central radius derivative
(step .001 nm). Each hypothesis allows radii 142.08 nm and ±.02 nm
around it. A shared threshold covers the three discrete values only.
Compare order 12/16 at 16/24 Gauss nodes. Relative field changes
normalized by nominal uniform amplitude stay below 10⁻¹².
This is a numerical integration check. No stray light or real aperture
implementation is assumed.

With 70% efficiency, 10 dark counts/s per detector, field and reference
gain radii .001, and field_error 0 or 10⁻⁵, direct 100 s passes 0/72 at
the 5% risk limit. For balanced detection the total-power control
instead selects the normalized nominal uniform field. The common
reference has 10⁻¹⁵ W. Only radius rejection passes any cases.

| design → test nm | 100 s | 1000 s |
|---|---:|---:|
| 532 → 532 | 1/24 | 3/24 |
| 532 → 488 | 0/24 | 0/24 |
| 488 → 488 | 3/24 | 4/24 |

接收模式按目标场在指定零空间的正交投影构造。独立复增益误差与
附加场误差均在分束前给定。计数差使用两端口最坏均值，故上界超标
不能证明实际共同误差下不可辨。三种离散半径共用判据，未包络其间
连续半径。532 nm 设计直接用于 488 nm 无一过关，重新设计能改善
部分环带。原 488 nm 振幅 2/10 不改判，未采用实测计数。

### Common reference uncertainty / 共同参考光误差

`os_photonics.shared_reference.assess` takes first and second,
two lists of (complex center, radius) disks in √W for one coherent
receiver. Supply wavelength_nm, reference_W, reference_error (relative
amplitude radius), efficiency, seconds and dark_s per counter.
Use coincidence(first, second) to recover a common amplitude when
possible. This witness allows separate nuisance parameters under
the two hypotheses. One common reference then gives identical means
on both outputs. A missing witness proves no separation guarantee.

For signal a and real reference r, radii e and h, the sum of the
output powers is at most (|a|+e)²+(r+h)². Their difference lies
within 2(er+h(|a|+e)) of 2r Re a. With total and difference count
means S and D, the log moment generating function of the count
difference is S(cosh t−1)+D sinh t. For a right tail, bound both
terms above at positive t. For a left tail negate the difference.
The integer decision threshold uses the midpoint between the two
closest worst-case difference means. The bound allows a fallback
guess (risk 0.5). Calculations use floating point.

Run `python -I tests/shared_reference.py` for sampled independent
Skellam controls and `python benchmarks/shared_reference.py` for
the dark_port cases. Each bound uses its own fixed threshold. Choose
the smaller of the two design bounds before collecting any counts.
No exposure duration is chosen from data.

同一参考光照射两个输出端时，利用总和与差值的联合结构，100 秒仍
4/72，1000 秒从 7/72 提高至 9/72。新增通过项为 532 nm 的
30–60° 无附加场误差，及 488 nm 重新设计的 120–180°、附加
相对场误差 10⁻⁵。三种设计与测试波长组合依次有 14、21、12 /24
找到同一接收复振幅，可造成该端口两个输出的计数分布相同。此结论
限于允许各候选有独立误差的单端口模型，未判定全场可辨性。

### Robust field projection / 复场投影间距

`os_photonics.port_margin.design(first=..., second=..., reject=...,
gain_error=..., field_error=..., iterations=256, corrective=True)`
takes two nonempty arrays of complex field vectors in √W and one nominal
field to null exactly. Each vector f allows an independent unknown complex
multiplier within gain_error of unity and an additive ball of radius
field_error times its original norm. For unit receiver v use Re(v†f).
The lower bound uses the smallest second-family projection minus the
largest first-family projection over the uncertainty sets. A positive
result returns the receiver. Otherwise no receiver is reported.

Project both families off the complex span of reject. A convex mixture
of second-minus-first differences bounds every receiver's minimum gap
above by its norm. Start at the difference of the two nominal centroids.
For the current unit direction, obtain the worst difference by explicit
disk and ball supports. Step toward that difference or, with corrective
enabled, minimize the norm over active points, dropping vertices when
a weight reaches zero. Inspect upper−lower in √W. The lower bound
allows the zero receiver when no positive margin is found. The search
uses floating point and an iteration cap. Convex mixtures need not be
physical fields. The objective does not directly optimize count risk.

Run `python -I tests/port_margin.py` and
`OPENBLAS_NUM_THREADS=1 python benchmarks/port_margin.py` with and
without `--corrective`. Use the dark_port conditions and the common
reference bound above. Train on three radii and challenge the same
receiver on a seven-point set including offsets ±.005 and ±.015 nm.
Reported gaps are normalized by nominal uniform amplitude. One design
can occur in two wavelength tests.

在 24 个设计与检验组合中，两点线搜索 7 个未找到正间距，活跃点
修正后 5 个。最大归一化上下界间距从 7.51×10⁻⁶ 降到 9.38×10⁻¹³。
三半径与七半径的共用阈值检查结论一致。仅消标称场在 100、1000 秒
均 0/24，加消半径导数为 4/24、9/24。两种间距优化也均为 4/24、
9/24。未找到正间距计入未通过，不代表这些不确定输入可由实物实现。
未证明连续半径覆盖。

### Continuous radius, fixed receiver

Use one thread with python-flint (tested on 0.9.0). In
`os_photonics.radius_field`, `prepare` takes decimal strings or integers
for the physical inputs as in `radial_enclosure`, with interval half-width
h and disk radius d in nm. Reuse the resulting model in `project` with
direction cosines and pairs of binary64 complex weights. Pass any receiver
conjugation in the weights. The sum is w₁ S₁ + w₂ S₂ at each node.

Continue only the finite multipoles into the complex radius disk, checking
the matching denominators on a containing box. At N Chebyshev roots,
project before bounding variation by the sum of nonconstant coefficient
magnitudes. The contour interpolation remainder is at most

    sup_disk |projection| × d/(d-h) × (h/(d-h))^N / 2^(N-1).

This follows from the ratio of the monic nodal polynomial on the real
interval to its modulus on the circle. Add the real-radius multipole
tail times the sum of absolute weights. The output includes a direct
interval comparison. Unresolved matching or tail tests raise an error.

Run `python -I tests/radius_field.py` and, with NumPy and SciPy,
`python benchmarks/radius_field.py`. For R = 142.08 ± 0.02 nm and
d = 0.25 nm, both (order,N) = (8,8) and (10,10) covered all 216 ODE
checks each. With order 10 the direct disk radii spanned 5.74e−8 to
2.52e−7 √W and projected interpolation gave 7.87e−15 to 4.38e−10 √W.
Receiver construction and counting estimates use floating point.

连续半径包络仅适用于指定的 24 点角度模型。先投影再估计半径变化，
复半径延拓只用于有限阶，余项另按实半径上界计算。两档阶数在
100、1000 秒各有 4/24、9/24 的合成条件达到 5% 风险上界。
这些结果未覆盖连续角积分、接收器制造与标定误差的全部来源，
也未验证体素空间收敛或实测可辨性。

### Continuous annular receiver / 连续环带接收

Use the same model in `radius_field.annulus(model=model, band_deg=(30,60),
receiver=[(1,0),(0,1j)], irradiance_W_m2=1000)`. The forward beam is
lab x, with the same lab polarization for the counter beam. For polar
cosine μ in the band with midpoint c and half-width h, row l multiplies
P_l((μ−c)/h) √((2l+1)/(2h)) for S1 and S2. The two azimuthal factors
are those of the scattered field (each has squared integral π).
The binary64 receiver is normalized and conjugated internally. The
returned enclosure in √W includes i/k, with k in inverse metres.

Convert each T_j(μ) to this local polynomial basis by the three-term
recurrence for multiplication by μ. Integrate via orthogonality before
radius interpolation. A uniform componentwise tail contributes at most
√(4h) times its magnitude before field scaling. For `norm_upper`, bound
each finite coefficient across radius separately and apply Parseval,
then add the tail once. A receiver perturbation of L2 norm δ adds at
most δ times the incident field norm at that receiver, including gain
and field uncertainties.

Run `python -I tests/annular_port.py` and `python benchmarks/annular_port.py`.
The 24-node design defines a degree-23 receiver through discrete Legendre
projection. Orders 8 and 10 each covered 432/432 independent ODE checks
(24 and 32 angular nodes, nine radii). Synthetic worst-case risk upper
bounds ≤5% at 100 and 1000 s gave the following counts out of 24.

| δ | 100 s | 1000 s |
|---|---:|---:|
| 0 | 4 | 9 |
| 1e−6 | 4 | 9 |
| 1e−5 | 2 | 4 |
| 1e−4 | 0 | 0 |

环带内按方向余弦展开两偏振接收模式，连续积分使用解析多项式矩和
余项界。表中 δ 是假设的归一接收模式 L2 误差上限。模式设计和计数
仍用浮点。没有独立仪器标定，风险上界超标时辨识能力未决。

### Signed error budget / 复场误差分解

With NumPy, call `os_photonics.modal_budget.decompose` on complex arrays
(direction, component) with common phase, units and nonnegative quadrature
weights. Use direct, reverse readout, two single substitutions, both
substitutions, separate integration and the boundary reference. Average
each substitution over the two possible orders. The five differences sum
to direct minus reference. The returned Gram matrix uses conjugation on
the first argument and divides by the squared reference norm. Its real
row sums (`signed_squared`) sum to squared relative error. A negative row
reduces that sum. Cancellation compares the residual norm to the sum of
the five individual norms. This attribution depends on the chosen path.

Run `python benchmarks/third_mode.py | python benchmarks/modal_budget.py`
with one BLAS thread. In the 36 synthetic rows the largest signed
contribution came from E₂ in 28 and integration in eight. At +1, [001],
six cells, d=.003, the five relative norms in order were 4.110%, 0.892%,
5.124%, 7.319%, 0.000215%. The full 13.286% error is smaller than their
sum. The E₁,E₂ interaction was below 3.4e−15 throughout, as expected
for the linear readout of the two fields.

五项依次为直接与互易读出之差、仅一阶与仅二阶场的对称归因、体素与
分壳积分之差、分壳积分与边界之差。各项共用参考范数，保留复交叉项。
原始、匹配、线性及直接三阶仍分别仅 6、6、0、18 项通过复场门槛。
分解闭合只验证代数关系，不能证明力、力矩或离散模型收敛。

### Joint timing and gain / 时移与相关增益

Use `os_photonics.timed_gain.infer` with the same inputs as heat_windows,
adding a real `slope` per channel and a common `eta=[lo,hi]`. The AC
multiplier becomes (x+i y)(1+s η), positive response factor required.
DC offsets remain independent. Optional `calibrations` rows [s, y, e]
enforce |1+s η−y| ≤ e with exact binary64 rational arithmetic. Within
a box of complex radius r about c and drift half width h about t,
the multiplier spread is bounded by (1+s t)r+|s|h(|c|+r).
Apply the heat_windows phase test with this spread and recover shifts
at one common point. Frame calculations use floating arithmetic with
guards. An exhausted budget leaves unresolved boxes.

Run `python examples/timed_gain.py` with read-only Physics
be4e9b0499e537794ebf275d18ec012352901b27 on PYTHONPATH.
The example independently integrates witnessed frames at 18 nodes.
At s=±.002 and synthetic η=−.731, all 24 true cases admit witnesses
and all 24 swapped cases are incompatible both with and without
calibration. Reversing the second calibration slope excludes both
hypotheses before using temperature data. A full-period exposure
admits both, even with calibration.

两个通道共用复增益和响应漂移，曝光时移逐帧独立。合成测试中反号标定
本身已冲突，不能算作温度数据排除错误候选。整周期盲窗 48 项均有见证。
标定区间按二进制浮点输入精确求交，热读数判定仍属浮点数值证据。

### Orthogonal calibration probes / 正交标定探针

`radius_field.calibrated` accepts the model, polar band and forward
irradiance used by annulus. Supply `centers` and `errors` with one
pair per local Legendre degree, starting at zero. Each center is the
**conjugate** of the complex port amplitude measured with a unit
probe in the corresponding component. Use a common phase reference
and dimensionless binary64 centers. Give absolute disk radii as
decimal strings or integers. Probe amplitudes must use the same
power normalization as the signal. Do not normalize these readings.

For a passive port of norm at most one, subtract the sum of squared
minimum magnitudes max(0,|center|−radius)² from one. Negative spare
power excludes the calibration. Otherwise bound the unmeasured part
by the square root of the spare power times the remaining finite
field norm. The measured error uses a sum of disk radii times modal
amplitude bounds. Contract the centers coherently first, then add
both errors and a single full-receiver multipole tail. The result
is an outer bound. Unmeasured modes need not vanish.

正交探针分别输入两分量，读数需有共同相位和功率基准。只测常数模式
时，两个反号奇模式可给出完全相同的标定读数。程序按被动性限制剩余
能量，不能将没有测到的响应置零。

Run `python benchmarks/receiver_probes.py`. With k=2 degrees (four
complex readings), no row reached the 5% risk bound. For k=4,8,12
degrees, each order gave 4/24 and 9/24 at 100 and 1000 s with 1e−7
disk radii. Increasing the radii to 1e−5 yielded 0/24 and 1/24.
读数中心取合成设计系数。以上假设标定误差有硬界，未计入获得这些
复读数所需光子数、参考稳定性或真实仪器系统偏差。

### Finite calibration counts / 有限标定计数

Use `os_photonics.probe_counts.infer(counts=rows, photons=N, alpha=.005,
phase_error_rad=0)`. Each unit probe has four raw integer counts through
10¹⁵, ordered plus and minus at reference phase 0, then plus and minus
at π/2. Require a linear unsaturated balanced instrument. At port
response z, phase θ, expected counts are D + N |z ± exp(iθ)|²/2,
with equal dark means D within a pair. N is the known effective
detected photon number **per input per phase**, the same for signal
before port loss and for reference. Common dark means cancel.

Invert Poisson Chernoff bounds with a union bound over both tails of
every count in this fixed calibration. Difference the intervals and
divide by 2N. The returned centers conjugate the quadratures for
`radius_field.calibrated`. A phase error δ in either exposure adds
at most √2 δ |z| to the disk radius. When √2 δ < 1, bound |z| by the
noisy disk's outer magnitude divided by 1−√2 δ, capped at unity.
Counting bounds use floating arithmetic. Alpha is per calibration,
without simultaneous coverage across separately calibrated designs.

读数由两相平衡曝光获得，探针和参考入射等效光子数已知，每对暗均值
相等。每个标定组单独预留 0.005 失覆盖概率，再检查 0.045 条件风险
上界。仅对预定方案适用，不能据一次抽样宣称筛选后仍有同样的保证。

Run `python benchmarks/shot_probes.py` with seed 71043. Eight complex
probes per design, dark mean 10, zero injected phase error. All 36
synthetic calibrations covered their coefficients. At both orders
the counts meeting the conditional bound out of 24 were as follows.

| N | ideal 100/1000 s | δ=1e−5 rad 100/1000 s |
|---|---|---|
| 1e10 | 0 / 0 | 0 / 0 |
| 1e12 | 2 / 4 | 0 / 1 |
| 1e14 | 4 / 9 | 1 / 3 |

The zero-error design control gave 4 / 9. No detector dynamic range
or phase stability was measured. 相位误差列使用同一组读数放宽标定误差，
没有注入额外漂移。计数是合成累积量，未验证实物读出条件。

### Common reference drift / 共用参考相位漂移

If a single unknown reference phase applies across both quadratures
and **all** probes, first infer coefficients in that rotated frame.
Include only independent residual phase errors at this step. A global
rotation preserves the passive norm and the unknown complement bound.
After coherent projection, call `probe_counts.common_phase` with
the resulting disk and the common `half_rad`. The radius increases by
2|center| sin(min(π,half_rad)/2). The centered error disk already covers
all rotations of its own uncertainty.

For two contributions +0.5 and −0.5 the projection remains zero
under any common rotation. Opposite 0.01 rad drifts give magnitude
sin(0.01). Probe-specific drift therefore requires separate control.
Use `python benchmarks/shot_probes.py | python benchmarks/common_phase.py`
to reproduce the comparison from the same synthetic counts.

所有探针和两相曝光必须共享同一参考偏移，才能在复投影后统一放宽。
逐探针误差应另计。相反方向的漂移能破坏零点，不能仅因共用一台仪器
就认定参考误差完全相关。

For N=1e14, allowing a common 1e−5 or 1e−3 rad gave 4/24 and
9/24 at 100 and 1000 s. Adding independent 1e−6 rad left 4/24
and 8/24. At 1e−5 rad independent error these fell to 1/24 and 3/24.
两档共用漂移下通过数相同不表示风险上界相等。计数与参考稳定度仍为合成。

### Signed shell reconstruction / 带符号角模内场重建

Call `os_photonics.winding_fit.reconstruct` on beam-frame Cartesian
points and fields (N by 3), positive cell volumes and outer shell targets
(M by 3). Use lengths in nm, volumes in nm³ and a single known integer
azimuthal order m. Split into circular components along (x±i y)/√2
and axial z. Their scalar orders are m−1, m+1 and m. For scalar order j,
factor out ((x+i sign(j)y)/R)^|j| and fit products of Legendre polynomials
in 4r/R−3 and z/r up to a chosen total degree. The fit minimizes the
volume-weighted residual in the original field, avoiding division by
the angular factor at the poles. Ignore samples inside R/2. Rank loss
or condition above 1e8 raises ArithmeticError.

For the single winding example, reconstruct the first two field terms,
then integrate the third source on a meridian. The zero array at order
zero is a placeholder for this calculation only. No first-order readout
from that placeholder is valid. Run with one BLAS thread.

```sh
python -I tests/winding_fit.py
python benchmarks/third_mode.py | python benchmarks/winding_fit.py
```

在同一组格点分别使用连续内场样本和体素解。已知单一角绕数才可使用
该重建，不能把其他绕数组分丢弃后解释为无条件的求解精度改善。
条件数只诊断拟合矩阵。参考振幅未用于拟合。

| Degree | Sampled amplitude / power | Voxel amplitude / power |
|---|---:|---:|
| 2 | 18 / 18 | 8 / 8 |
| 3 | 36 / 36 | 20 / 22 |
| 4 | 36 / 36 | 22 / 22 |

Each column uses all 36 cases. Original raw, matched, linear and
direct third-order amplitude counts remain 6, 6, 0 and 18.
At [001], six cells, positive winding, the degree-four fit on continuous
samples gave 0.188% amplitude error. With voxel fields this rose to
4.68%, with a worst case across the grid of 10.83%.
四次重建在连续内场样本上通过全部工况，体素解仍有 14 项复场失败。

### Shared frame triggers / 公共触发时移

Use `os_photonics.paired_time.infer` (NumPy and SciPy) with the
timed_gain inputs. Supply at least two frames per channel and align
their indices by trigger. Start times and durations can differ.
The common shift is limited by the smallest allowance within each
trigger group. Pairing is a physical synchronization assumption.

Within a search box, linearize each complex multiplier and frame
phase about the center. For multiplier center c, gain g, respective
radii r and q and phase half-width h, bound omitted terms by

    r q + (g r + q (|c| + r)) h + |g c| h²/2

times the magnitude of the finite-exposure phasor. Eliminate
each channel's DC by comparing every lower endpoint against every
upper endpoint. A linear program proposes a trial or separating
weights. Check the trial against nonlinear exposures, or test the
nonnegative weighted inequalities against the box with remainder
allowances before exclusion. This is a floating numerical test.
A failed optimization alone cannot exclude a box.

Run `python examples/paired_time.py` with the same read-only Physics
as timed_gain. Among 192 synthetic rows the largest search used 587
boxes. With and without calibration, 24/24 true hypotheses had
witnesses and 24/24 swapped hypotheses were excluded. Both hypotheses
remain possible for every full-period pair. Calibration reversal
still excludes both on calibration data alone.

同一触发序号的各通道必须有共同曝光偏移，各自仍有独立直流偏置。
两个相同信号通道若出现反向时移，独立拟合有解但公共触发可判空。
见 `python -I tests/paired_time.py`。未决盒表示尚未完成判定。

### Synchronous unit pilot / 同步单位导频

Use `probe_counts.pilot` on matched signal and unit pilot rows, each
ordered as in infer. Each pair of quadratures must share the same
rotation, with the signal and pilot rotations differing by at most
differential_rad. Split alpha equally between the two count arrays.
A pilot disk missing the unit circle is incompatible. If it includes
zero, return unresolved. Otherwise rotate the signal by the negative
pilot argument. Its phase uncertainty includes the tangent half-angle
asin(radius/|center|) plus the mismatch bound. These are floating
outer estimates conditional on the declared calibration model.

Run `python benchmarks/pilot_phase.py` for #1110 registration 8229562314.
Seeds 71043, 80122, 80123 reproduce the original signal, unrotated
pilots and alternating ±0.001 rad injections. Each cell counts the
100 / 1000 s passes out of 24 at 0.045 conditional risk after reserving
0.005 for calibration. Counts agree for both injected settings and
both orders. Each design uses eight more four-count rows.

| Signal photons | Pilot photons | matched | 1e−5 rad mismatch allowance |
|---|---|---|---|
| 1e12 | 1e12 | 1 / 3 | 0 / 1 |
| 1e12 | 1e14 | 2 / 4 | 1 / 2 |
| 1e14 | 1e12 | 3 / 6 | 1 / 3 |
| 1e14 | 1e14 | 4 / 9 | 2 / 4 |

Either exposure at 1e10 gives zero passes. The synthetic injections
share rotation exactly. The mismatch column enlarges uncertainty.
A missing differential allowance can lose coverage even at high
counts, as tested with a separate 0.001 rad mismatch.

逐探针增加同步单位导频，允许不同探针相位不同。两相读数须共享同一
旋转。任一曝光降至 10¹⁰ 都没有通过项。最高档能恢复理想通过数依赖
单位导频、照度和同步假设。未确认真实相位相关、饱和、漂移或曝光能力。

### Opposed Jones fields in an angular shell / 非径向壳层的反向偏振

Install with NumPy and SciPy ≥1.15. Use `os_photonics.green_jones.basis`
with the inputs of `green_stress.series` except spin and counter. Provide
a passive profile, with signed azimuthal harmonic coefficients in the
index contrast as functions of normalized radius and polar cosine.
Pass the unchanged dictionary as channels to `illuminate`, with a series
degree and two complex xy pairs (forward along +z and reverse along −z).
Both use lab axes, exp(−iωt), vacuum and a common origin. Unit squared norm
represents irradiance_W_m2 for each wave. Pass the returned radiation to
`vector_shell.surface_stress` with energy=True for net inward watts, force
and torque about that origin. Use the explicit waves in radiation.
Circular defaults there are inactive.

For each lab spin s=±1, project both fields onto (x+i s y)/√2.
The forward and reverse projections f and b weight the standing waves
with reverse factors ±1 by (f±b)/2. Sum outgoing **fields** before
computing power. For a scalar phase multiplying one field, quadratic
observables have form C+A cos φ+B sin φ. Give `phase_bounds` samples at
0, π/2, π, 3π/2 in order, center_rad and half_width_rad. It returns
componentwise extrema including interior stationary points. These
floating estimates assume fixed amplitudes, linear response and a single
phase. Different extrema need not share one phase.

合成壳层由四个驻波通道合成。两个方向都使用实验室的 x、y 基，
复振幅在球心取相位。先叠加复场，再取功率。四相读数适用于单一相位
变化和固定幅度的线性系统，各分量极值未必能同时达到。需另查截断、
网格和材料被动性，不能由级数阶数推断精度。

Run `python -I tests/green_jones.py` and `python -I benchmarks/green_jones.py`
after installation. See [the frozen protocol](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232825694).
The synthetic 532 nm study compares sparse Green volume integration and
exterior stress with a coupled angular collocation solution and angular
momentum transfer. Both use spherical harmonics. The last observable
sums scattered watts outside m=±1. A direction code of zero leaves the
sign open. Read passed separately for endpoint accuracy.

The original j=3 fourth-order expansion reaches m=13, beyond both
registered cutoffs 10 and 12. The installed test reproduces the
rejection. [Supplementary orders 13 and 15](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232877698)
are separate. For j=1 the first-order series misses every axial force
interval even though two net-power intervals pass. For j=2 all six
pass at both degrees. In both cases only two of six fourth-order
torque intervals exclude zero.

原 j=3 的 10 和 12 阶均不支持四阶展开，另登记 13 和 15 阶。
j=1 的一阶轴力区间全败，有两个净功率区间仍满足要求。j=1、2 的
四阶转矩各仅两个区间能定号。该连续模型没有验证体素内部场。

Fourth-degree endpoint checks pass all six windows for each of j=1,2
and the j=3 supplement. For j=3 both degrees meet the endpoint budgets,
but force direction resolves in four windows and torque in two.
三组四阶区间端点各通过 6/6。j=3 增补组一阶也通过，轴力与力矩
分别仅 4/6 和 2/6 可辨方向。

### Jones flux from dipoles / 反向偏振下的体素通量

Use `os_photonics.cylindrical_recoil.jones_flux` (NumPy and SciPy)
as for circular_flux, replacing spin and counter by complex xy pairs
forward and reverse. Both pairs refer to the same transverse and
direction × transverse axes through the origin. Supply moments solved
for both waves together, or sum the separate complex dipoles first.
A field of squared norm one carries irradiance_W_m2 in vacuum.
For each propagation direction project the moments against the incident
plane wave for extinction. For angular momentum replace that incident
polarization by i times its cross product **with z on the left**, where
z is direction. Subtract outgoing power weighted by m and divide by
angular frequency for axial torque. other_W excludes both incident
orders ±1. The returned torque includes the incident contribution
even when the two incident polarizations differ.

Run `python -I tests/jones_flux.py` and `python -I benchmarks/voxel_jones.py`
after installation. [Protocol](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232898720).
Each of the three synthetic profiles above uses six phase windows, two
orientations and three grids (6, 7, 8 cells across). Grid changes are
reported separately from flux quadrature changes. The matched diagnostic
subtracts the voxel result for a uniform sphere and adds the uniform
continuum value **before** finding extrema. This observable substitution
has no corresponding solved internal field or guaranteed positivity.
The profile is sampled at cell centers including extrapolation outside
the radius for partially filled boundary cells.

先叠加两束波的复偶极矩。用同一实验室基下的入射偏振和 i(z×E)
分别求消光和角动量，扣除出射贡献。非目标功率排除 m=±1。部分填充
格沿用中心外推。匹配法只在观测量上减去同格均匀球并加回连续均匀球；
不保证功率非负，也未修正内部场。网格变化单列，不能用外场积分
稳定性代替空间收敛。

| Endpoint checks / 端点核对 | Fz | Tz | Net | Other | All four |
|---|---:|---:|---:|---:|---:|
| Direct / 直接 | 40/108 | 0/108 | 2/108 | 62/108 | 0/108 |
| Matched / 匹配 | 55/108 | 55/108 | 79/108 | 81/108 | 26/108 |

Of 96 intervals with resolved reference force sign, direct predicts
17 opposite signs and matched 16. All 16 matched reversals occur
for j=3. The 36 resolved reference torque signs agree in both methods,
despite direct torque missing the endpoint criterion in every case.
All 18 aligned j=1 matched rows pass jointly, but none survive rotation.
The two six-cell exterior stress checks differ from the Fourier–Bessel
result by at most 8.33e−35 N, 1.58e−40 N m and 4.04e−24 W.

参考轴力可定号的 96 个区间中，直接与匹配分别错判 17、16 个；
匹配反号全在 j=3。参考转矩能定号的 36 项同号，直接转矩精度仍
全败。j=1 匹配沿网格轴联合通过 18 项，转动后零项。

### Odd shell harmonics / 奇次谐波对照

Run `python -I tests/jones_parity.py` and `python benchmarks/jones_parity.py`
after installation. The benchmark imports an adjacent script.
[Registered cases](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232992426)
retain both orientations, six phase windows, cells 6 and held cells 7.

For j=1,3 a half turn about the beam flips the index contrast and
both incident fields. A common field sign has no effect on quadratic
observables. Average matched transfers for opposite contrasts (even).
For j=3 only, rotating both input polarizations by angle β produces
constant and second harmonics in β for each axial observable. The
material has 120° symmetry, eliminating both second harmonics. Average
the original and 90° rotated illumination (rotated), or also reverse
the contrast (both). Always average at fixed phase before computing
extrema. This is an observable diagnostic on multiple voxel solves.
It neither constrains arbitrary shapes nor corrects the internal field.

奇数 j 的壳层转半圈等于扰动变号，两束电场同时变号不改变二次量。
仅 j=3 组另有三重对称，轴向二次量随照明旋转只可能含常数与二次
谐波，后者被三重对称排除。可将两束偏振同转 90° 后与原照明结果
平均。先在相同相位下平均匹配观测量，再求上下界。

| j | Method / 方法 | Fz | Tz | Net | Other | Joint | Wrong Fz signs among resolved references |
|---|---|---:|---:|---:|---:|---:|---:|
| 1 | matched | 12 | 12 | 22 | 22 | 12 | 0/24 |
| 1 | even | 24 | 24 | 24 | 24 | 24 | 0/24 |
| 3 | matched | 0 | 12 | 14 | 17 | 0 | 11/16 |
| 3 | even | 0 | 24 | 24 | 24 | 0 | 5/16 |
| 3 | rotated | 12 | 14 | 24 | 24 | 12 | 4/16 |
| 3 | both | 12 | 24 | 24 | 24 | 12 | 0/16 |

Each accuracy column counts passes out of 24. For j=3 the combined
average agrees on all 16 resolved force signs, but misses all 12 oblique
force endpoint tests. The seven-cell grid is held for this comparison
only. It was already used in the earlier direct and matched study.
Each profile has just eight resolved reference torque signs.
各项精度分母均为 24。j=3 两种平均合用后，可辨的 16 项轴力方向
均正确，斜向的 12 项轴力端点仍全败。7 格曾用于原匹配诊断，
只是本次平均法对照的留出。每种材料参考转矩只有 8 项可定号。

### Single signed winding / 单向角谐波

For a spherical background and a shell index perturbation proportional
to exp(i j φ) with |j| ≥ 3, each order k ≥ 1 of a convergent contrast
series shifts incident m=s (±1) to s+k j. The squared-index term shifts
twice at second order. No shifted term reaches either incident order,
so extinction is unchanged. Distinct m are orthogonal in the azimuthal
integrals for watts, axial force and axial torque. Subtract the extra
outgoing watts and their cos θ/c and m/ω moments from the uniform
sphere transfer. This assumes linear response, a single signed harmonic,
axial illumination and convergence. Real cosine perturbations generally
include both signs and can feed the incident channels again.

Use `os_photonics.cylindrical_recoil.winding_increment` with NumPy and SciPy.
Supply difference_moments as perturbed minus uniform complex dipoles
on identical sites with identical illumination, wavelength_nm, direction,
irradiance_W_m2, polar nodes, positive cutoff and signed integer winding.
Set first_only=True to keep just the two k=1 orders. This selects channels
from the full difference. It does not compute a derivative. omitted_W
sums rejected power inside the truncation only. The uniform transfer
must be added separately. A continuum selection rule does not guarantee
that dipole estimates within the selected channels are accurate.

单一有符号扰动的第 k 阶将入射角模 s 移到 s+kj。当 |j|≥3 且级数收敛，
不会回到入射通道。把非均匀与均匀体素复偶极之差投影到允许通道，
用额外出射功率及其轴向、角动量矩修正连续均匀球。只保留首对通道
也使用完整差场，不等于一阶导数。舍弃功率仅统计截断内。双向谐波、
非轴向照明或任意形状不适用。

Run `python -I tests/winding_selection.py` against an independent azimuthal
FFT, then `python benchmarks/winding_selection.py` (adjacent import).
[Registered study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233077141).

For j=3 (6, 7, 8 cells) and j=4 (6, 7 cells) both first-only and
all retained projections pass jointly on 33/36 and 23/24 phase windows,
respectively. The four misses in each method concern axial force on
the oblique grid. All 24 resolved reference force signs for j=3 agree.
No j=4 force sign clears the floor. Only 12 and 8 reference torque
signs resolve. Direct and matched each pass zero windows jointly.
In the continuum calculation the sum of absolute changes in m=±1
power stays below 1.04e−25 W, forbidden output below 1.78e−42 W.
Small forbidden power alone cannot check extinction phase.

两种通道筛选在 j=3 和 4 分别联合通过 33/36、23/24。四次失败均是
斜向网格的轴力。j=3 的 24 个可辨轴力方向全部相符，j=4 的轴力
方向全未决。参考转矩分别仅 12、8 项能定号。原直接和匹配联合
仍全败。禁戒通道功率小不能单独证明消光相位正确。

### Reflection constraints / 相位镜射约束

Use `os_photonics.green_jones.mirror_quadratures(samples, parity)` on
the four phase rows before phase_bounds. For equal opposed x and
exp(iφ)y inputs at the origin, reflecting z swaps propagation directions.
Rotating both fields by 90 degrees and removing a common phase maps φ
to π−φ. For rotation order ≥3 about z, the quadratic axial observables
are invariant to this polarization rotation. Also require the material
itself to be symmetric under z reflection. Axial force reverses sign.
Axial torque is a pseudovector and keeps its axial component. Inward
watts and summed power outside m=±1 are unchanged. Supply parity
[-1, 1, 1, 1] in that order. This projects a model using supplied
symmetry assumptions and cannot establish them from measured data.

相同幅度的正向 x 和反向 exp(iφ)y 入射经 z 镜射互换传播方向，
再把两束偏振同时旋转 90° 并去掉公共相位，等效于 φ→π−φ。
要求材料关于 z=0 镜像对称并有至少三重轴向旋转对称。轴力变号，
轴向力矩、净功率与非目标总功率不变。应在求区间前投影四相读数，
不能凭投影后的吻合判断真实材料具有这两种对称性。

Run `python -I tests/jones_reflection.py` for the negative control and
`python benchmarks/jones_reflection.py` for the
[registered check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233181634).

The prior j=3,4 rows agree field by field on all 60 common records.
With reflection their endpoint passes rise from 33/36 and 23/24 to
36/36 and 24/24. Held j=−3 at 27° improves from 22/24 to 24/24.
Only 24, 0 and 16 reference force signs resolve, respectively.
This uses the same conditional one-sided projection and continuum
uniform baseline. Direct dipole failures remain.

原有 60 行共同字段全部一致，镜射后 j=3、4 端点分别通过 36/36、
24/24。留出 j=−3 从 22/24 到 24/24。轴力方向分别只有 24、0、
16 个可辨，仍依赖单向选择与连续基值，原体素失败不变。

### Two signed windings in opposed beams / 反向照明和双绕向扰动

See [analytic axial flux / 解析轴向通量](jones_axial_flux.md) for a direct modal sum.

Use `green_jones.reweight(channels=channels, weights={3:1, -3:1j})`
on a two-harmonic result of basis() before illuminate(). Each weight
multiplies the original signed profile. For windings a and b, degree k
and incident spin s, each final order m satisfies
m−s=i a+(k−i)b. The integer i uniquely counts factors from a, so the
series coefficient is multiplied by the two weights to powers i and k−i.
Recheck the new profile for passivity and the output for convergence.
Use `python -I tests/jones_reweight.py` after installation.
For [12 reuse checks](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233264845)
the largest per-channel, per-degree Frobenius mismatch against fresh
integration was below 1.08e−17 nm.

Run `python benchmarks/jones_mixed.py` for the
[synthetic two-winding study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233223584).
The index perturbation is 0.003(2r−1)(u³+β conj(u)³) in the shell, with
u=(x+i y) exp(i 21°), normalized by radius. Separate adds independent
continuum increments relative to one common uniform sphere. First and
second use complete Green series through those degrees. Opposite signs
can return radiation to the incident channel at degree two. At |β|=1,
a vertical mirror plane is also present after rotation, removing axial
force for the opposed orthogonal pair. The original relative criterion
is retained even there. Use the resolution floor for sign decisions.

两个绕向允许二次耦合回入射角模。可按每阶终态 m 与入射自旋之差
恢复两种权重的幂次，重用四个驻波通道。权重改变后需另查被动性和
收敛性。独立积分与复用展开的吻合不验证截断误差。|β|=1 时还有
纵向镜面，正交反向入射轴力为对称零，仍保留原相对误差判据。

Separate and first each pass jointly on 22/36 phase windows. Second
passes 24/36, including all net and torque endpoints. For held β=i,
separate misses all six net windows (peak error 7.18e−17 W) and four
torque windows. For held β=−0.2+0.3i, separate misses two torque
windows. The twelve second-degree misses are near-zero forces at
β=1 and i, with errors below 9e−34 N. No direction is assigned there.

独立叠加与一阶各联合通过 22/36，二阶 24/36。留出 β=i 时独立叠加
的六个净项和四个转矩失败。β=−0.2+0.3i 时另有两个转矩失败。二阶
净项和转矩全部达标，β=1、i 的轴力十二项仍未达相对要求，不判方向。

### Radial and angular paths / 径向和角向路径

With three perturbations of the index, use
`saved = green_jones.radial_pair_basis(harmonics=profiles, **settings)`
for windings 0, j and −j with positive integer j. Supply the same
settings as basis(), omitting degrees. Pass
`green_jones.radial_pair_weights(expansion=saved, weights={0:.5, 3:1, -3:1j})`
for j=3 as channels to illuminate() with degree 0, 1 or 2.
The weights multiply each supplied profile. Supply the two unmodified
expansions together, and check the new index for passivity.

At second degree the incident azimuthal order receives both radial
squared and opposite-winding products. An extra zero-winding solve
isolates the former. The remaining terms in this order scale by the
product of the two angular weights. Each other order has unique
multiplicities at fixed degree. This decomposition applies to fields
before forming powers, torques or forces.

For the [registered synthetic cases](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234110420)
run `python -I tests/jones_radial_pair.py` after installation. All 16
reuse comparisons against fresh second-order integrations agree
within 3.8e−16 nm per standing wave and degree in Frobenius norm.
Run `python benchmarks/jones_radial_pair.py` for the independent
shell comparison. It adds a constant inside the parentheses of the
two-winding perturbation above, uses the previous endpoints and
reports an ablation dropping only the angular return paths.
The held geometry changes both radius and wavelength.

三种折射率扰动分别有 0、j 和 −j 绕向。二阶返回原入射角模的场
同时包含零绕向平方项和相反绕向乘积项。另算零绕向场后可分离两者，
先重组复场再算功率与力矩。仅限二阶，需复核新权重下的被动性。
16 组重新积分与复用差均小于 3.8e−16 nm，但这不约束级数截断误差。
另以连续壳层对照，留出组合同时改变半径和波长，无法单独归因。

### Dipole sidebands with angular returns / 有回返的体素侧带

For opposing signed harmonics use
`cylindrical_recoil.winding_increment(..., winding=3, paired=True)`.
For |j|≥3 the two sets ±1+kj for positive and negative k are disjoint.
Use the complex difference from an axisymmetric calculation at identical
sites. This function computes the recoil from those sidebands only.
In particular its negative net term is scattered power leaving in the
retained modes, not the total absorption. Supply the entire m=±1
response separately, including extinction and angular paths back into
those orders. A radial calculation alone can miss these returns.

Run the [registered synthetic test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234239948)
from an installation with NumPy, SciPy and Node.

```sh
python -I tests/jones_sidebands.py
python benchmarks/voxel_jones.py >original.jsonl
python benchmarks/jones_radial_pair.py >radial.jsonl
python benchmarks/jones_paired_voxel.py <radial.jsonl >paired.jsonl
```

Both the hybrid and radial controls use the same dipole sideband
difference. The hybrid uses second-degree Green m=±1 fields from all
three winding profiles. The radial control omits angular perturbations
in that continuum calculation. Mirror projects the hybrid under axial
reflection symmetry. Direct uses all dipole modes without subtraction.
The reference includes both continuum truncations and the stress check
from radial.jsonl. For hybrid comparisons, cross both polar quadratures
with all four central field estimates. Compare adjacent dipole grid
sizes separately. This does not repair the dipole internal field.

正负绕向扰动会回到 m=±1，paired=True 只计两侧散射的反冲增量，
其中净功率为负的侧带功率，不能直接作吸收使用。混合计算用连续
二阶场补入完整的 m=±1 通道，径向对照则在这两项忽略角向扰动。
镜射投影另需相应对称性。保留未修正体素与相邻网格差，不把混合
方法的表现归给体素内部场。

### Transferring error budgets / 误差预算迁移

In the preceding paired comparison each geometry supplies 72 windows.
For 142.08/532 and 161/488 nm respectively, the direct, radial, hybrid
and mirror methods pass jointly on 0, 20, 25 and 36 windows for the
smaller sphere and 0, 20, 22 and 36 for the larger. The two
hybrid variants meet all torque, net and sideband limits. The mirror
variant misses all 72 relative force tests at the symmetry zero β=i.
Of the other 72, only 48 give force signs.

Run `python benchmarks/jones_paired_transfer.py <paired.jsonl` for
the [retrospective test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234471224).
Use each method's four peak absolute endpoint errors on the smaller
sphere as budgets for the larger. Compare fixed budgets, scaling by
area (and wavelength for torque), and multiplying that second rule
by the square of the size parameter ratio. Even this third guess
covers just 6/72 hybrid windows and zero mirror windows jointly.
All three rules leave every mirror sideband outside budget, despite
meeting the original accuracy limits. With fixed budgets the hybrid
reports a force direction at 24 symmetry zeros. Mirror avoids these
false directions. No empirical rule here certifies unseen cases.

两组各 72 窗，镜射混合在两组均联合通过 36 窗。β=i 对称零力仍
未过相对要求。以小球每量最大端点误差回顾性预测大球误差，比较
原值、按面积缩放（转矩再乘波长比）和另乘尺寸参数比的平方。
三种预算下镜射侧带均为 0/72 覆盖，但原准确度判据均通过。
原值预算使未镜射的混合方法在 24 个对称零力给出错误方向。

### Adjacent dipole grids / 相邻体素网格

Use `python benchmarks/jones_grid_transfer.py <paired.jsonl` for
[this retrospective comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234497777).
Each observable uses its larger endpoint change from the previous
grid as a budget on grids 7 and 8. The trained variant multiplies
by the peak ratio of endpoint error to change from all smaller-sphere
windows on those grids. A nonzero training error with zero change
disables the corresponding trained budget. Ratios and comparisons
use exact fractions of the stored floating values.

On the larger sphere none of the four unit rules jointly covers any
of 48 windows. The direct rule even gives one reversed force and
reports 14 directions at symmetry zeros. Training covers 18 direct,
39 radial, 39 hybrid and 42 mirror windows jointly. The trained mirror
rule misses six sideband budgets and gives no force direction. Its
force multiplier exceeds 1350. No convergence theorem underlies these
empirical multipliers.

取相邻格的最大端点差作本格预算，在大球 7、8 格的 48 窗中四种
方法均无联合覆盖。直接体素还有一个轴力反号和 14 个对称零误报。
以小球误差与格差之比的峰值作倍率后，直接、径向、混合、镜射
分别覆盖 18、39、39、42 窗。镜射仍漏 6 个侧带，轴力倍率超过
1350，失去全部方向。倍率不构成收敛证明。

### Two new geometries / 新几何留出

Run `python benchmarks/jones_voxel_holdout.py <paired.jsonl`.
The [registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234518991)
keeps β=−0.2+0.3i and radial coefficient −0.25+0.25i. It takes the
peak absolute errors over both previous geometries, either directly
or after dividing by area and, for torque, wavelength. Apply the
corresponding scale on the new sphere. Each result includes both
budget comparisons and the original accuracy tests.

| Radius / wavelength (nm) | Method | Joint accuracy / 36 | Fixed coverage | Scaled coverage |
|---|---|---|---|---|
|154 / 510|Direct|0|36|36|
|154 / 510|Radial|10|36|36|
|154 / 510|Hybrid|23|36|36|
|154 / 510|Mirror|36|36|36|
|175 / 480|Direct|0|0|0|
|175 / 480|Radial|14|30|32|
|175 / 480|Hybrid|15|25|31|
|175 / 480|Mirror|36|14|30|

Direct force reversals number five and eight before budgets. Both
budgets still give two reversed directions in the second geometry
and assert six signs on windows with unresolved reference directions.
The mirror variant retains 24 correct force signs per geometry.
The test concerns one angular family. Changing radius and wavelength
together cannot identify either effect alone.

表中分别检验原准确度及两种经验预算覆盖。插值组直接体素联合
准确度为零但预算全部覆盖。外推组镜射联合准确度全过而固定预算
仅覆盖 14 窗。直接体素加入任一预算仍有两例轴力反号及六例参考
未决时给出方向。镜射每组可辨 24 个轴力方向。同一角向族下半径与
波长同时改变，不足以单独判别两种影响。
