# Finite-surface momentum check / 有限包围面动量检查

Install NumPy with OS Photonics. From an installed checkout run
`python benchmarks/surface_force.py` (the benchmark also imports
SciPy). For the independent field reconstruction alone use

```python
from os_photonics import solve
from os_photonics.vacuum_stress import integrate

q = solve({"task":"examples"})["radialsphere"]
r = solve(q)["result"]
for nodes in (16,24,40):
    print(integrate(source=q["source"], wavelength_nm=q["wavelength_nm"],
                    irradiance_W_m2=q["force_irradiance_W_m2"],
                    object_nm=r["radius_nm"], surface_nm=1.6*r["radius_nm"],
                    counter=q["counter"]["amplitude"], terms=r["terms"], nodes=nodes))
```

Use vacuum, exp(−iωt), a unit real polarization transverse to a unit
direction (default x and +z), and the same lab polarization on the
opposite beam. counter is its complex [real,imaginary] amplitude at
the origin, [0,0] for one beam. Normalize to forward irradiance.
All lengths are nm. Supply one of

* terms from a sphere centered at the origin, 1–32 consecutive orders
  of single-beam a,b. The routine drives them with both waves.
* moments from a converged voxeliter calculation with exactly the
  same origin, waves and material. Each moment_nm3 is already driven.

Use an enclosing vacuum sphere of radius surface_nm centered on the
origin, strictly larger than the supplied object bounding radius
object_nm. Verify the geometry and source normalization separately.
Return force_N, its projection longitudinal_N, torque_Nm about the
origin and absorption_nm2 from net inward flux. These totals cannot
be assigned as traction or heat density on the object.

Integrate on nodes Gauss points in polar cosine and 2×nodes uniform
azimuths. For spherical modes use the beam frame, outgoing Hankel
waves and their tangential derivatives. Magnetic field follows by
duality, exchanging a and b, rotating polarization by 90° and reversing
the backward-wave sign. For dipoles use the lab frame and full
near fields. For p in nm³, distance r, unit separation u and q=kr,
the normalized magnetic contribution is

    exp(iq) (q²+iq) (u × p) / r³.

Measure H in electric units by multiplying by vacuum impedance.
For surface normal n, sum Re[F(F*·n)]−n|F|²/2 for E and H. Multiply
by forward irradiance divided by c. Integrate r × traction for
torque and Re(E × H*)·n for normalized power. Remove pure incident
terms algebraically. Check both surface radius and angular resolution.
High orders near a source and cancellation at large radius can cost
precision. No automatic error certificate.

[Fixed test](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222246225).
At 1.6R and 2.2R the two lossy profiles of opposite gradient pass
the 1e−27 N vector and .001 nm² absorption checks at all three
resolutions. The six-cell sphere fails at 1.6R and 16 polar nodes,
with axial and diagonal illumination giving vector discrepancies
3.20e−26 and 4.76e−26 N. The diagonal absorption discrepancy is
.00316 nm². Both pass at 24 and 40 nodes and at all tested resolutions
for 2.2R. A separate displaced dipole checks torque and optical work.

双束以原点为共同相位参考，真空中使用同一实验室线偏振。输入单束
球多极系数或已经受双束驱动的体素偶极矩。半径用 nm，力矩相对原点。
例程独立重建包围面电磁场，去掉纯入射项后积分应力及坡印廷通量。
模型仍共用原系数或偶极矩。1.6R 的 16 点体素对照未通过，增加角度
节点后复现原力，包括等价旋转反号。因此没有验证空间收敛。包围面
积分不提供真实物体上的载荷分布。

## Spin transfer / 自旋与散射力矩

For a common lab polarization, pass jones as two complex pairs of
unit combined norm. The first axis is polarization, the second is
direction × polarization. Both beams use this same basis. For the
sphere rotate the scattered x solution by a quarter turn, rotating
the observation point back as well. For dipoles solve for the selected
incident polarization first. Changing jones alone leaves the supplied
dipole moments unchanged and gives an inconsistent flux.

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/spin_stress.py` with NumPy.
The [fixed test](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222325235)
compares stress torque at 2.2R with s P_abs/ω, using each solver's
own absorbed power. Here s is +1 for (x+i y)/√2, −1 for (x−i y)/√2,
even for the reverse beam. Both 24 and 40 polar nodes give the same
pass counts at 1e−32 N m tolerance. All four continuous sphere cases
pass. All 24 voxel cases fail this continuous-symmetry test. For +1
and the six-cell lossless sphere the grid gives 2.095e−31 N m on axis
and 3.828e−31 N m on the body diagonal. At eight cells these are
7.922e−32 and 1.472e−31 N m. Reversing spin reverses torque.

For an independent check, call azimuthal_recoil with moments, wavelength_nm,
irradiance_W_m2, spin, direction, nodes and an odd number of azimuths.
Supply plane-wave excitation through the origin with the same lab
circular component on both sides. The far field in the rotating polar
and azimuthal basis transforms under axial rotation by an argument
shift. Each Fourier mode exp(i m φ) therefore carries m units of
**total** axial angular momentum per photon. Write P_m for its power
from scattering_nm2 times forward irradiance and 1e−18. Since the
incident field has index s, extinction removes s units per photon.
Energy balance gives

    torque = [s P_abs + Σ (s−m) P_m] / ω.

The sum divided by ω is excess_torque_Nm. For the six-cell absorbing
case and s=+1, the dominant other mode on axis is −3 (0.18420 nm²),
on the diagonal −2 (0.45199 nm²). Fourfold and threefold rotations
allow these channels. Repeat with more azimuths to check aliasing.
The test compares 25 and 41 azimuths and uses 16 polar nodes.

圆偏振沿正反两束共用实验室坐标，正负自旋分别测试。连续球只有吸收
带来的轴向力矩，离散球还能将功率转到其他方位阶数。无吸收时体素
模型也得到非零力矩。远场傅里叶分解与近场应力积分使用同一组偶极矩，
可交叉检查角动量通量，不能证明体素球具有连续旋转对称性。方位采样
不足可能将高阶折叠到低阶。

## Graded sphere and angular power / 渐变球和角模功率

With the installed package, Node, NumPy and SciPy run

    python -I tests/cylindrical_recoil.py
    OPENBLAS_NUM_THREADS=1 python benchmarks/graded_spin.py

The [fixed comparison](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222613385)
uses the [half-core index ramp](radialsphere.md) at d=±0.001, R=142.08 nm,
λ=532 nm, vacuum and exp(−iωt). The forward wave has 1000 W/m², the
reverse wave has relative amplitude i at the centre and both have
s=+1 in the same beam frame. By axial symmetry the two orthogonal
linear polarizations have equal absorption and no cross term. Thus
the independent SciPy radial solution and Legendre intensity integral
for linear polarization give the circular reference torque P_abs/ω.
Orders 12 and 16 and the JS integrated local loss agree within
6.1e−39 N m. This comparison does not bound the radial truncation.

Use os_photonics.cylindrical_recoil.amplitudes with moments from
voxeliter, unit direction, wavelength_nm, Gauss nodes and positive
integer cutoff M. It returns orders −M…M, polar cosines, weights
including 2π, and tangent amplitudes F in nm. For each dipole of
cylindrical coordinates (r,α,z) use Cartesian phase coefficient

    B_m = exp(−ik z cos θ − im(α+π/2)) J_m(k r sin θ).

Project k² times the dipole vector using B_(m−1) and B_(m+1)
for rotating transverse axes and B_m for z. The integrated cross
sections in nm² are weights @ (abs(F)**2).sum(axis=2). Increase M
and nodes separately. No periodic folding occurs here, but omitted
orders still carry power. The single-dipole test checks phases on
axis and integrated power and angular momentum off axis.

Sixth-moment sites sample the local index without optional homogeneous
field corrections. For 6, 7 and 8 cells across, both gradients and
both orientations, all three errors strictly decrease on each step.
Zero of 12 pass each absolute limit (1e−32 N m for torque against
either the continuum or the voxel heat, 1e−17 W for other modes).
For d=+0.001 the observations are

| Direction | Cells | Stress minus continuum (N m) | Stress minus voxel heat/ω (N m) | Other power (W) |
|---|---:|---:|---:|---:|
| axis | 6 | −5.293e−29 | 1.308e−31 | 1.157e−16 |
| axis | 7 | −4.315e−29 | 7.687e−32 | 6.804e−17 |
| axis | 8 | −3.465e−29 | 5.108e−32 | 4.522e−17 |
| diagonal | 6 | −9.745e−29 | 4.392e−30 | 5.187e−15 |
| diagonal | 7 | −7.726e−29 | 2.329e−30 | 2.750e−15 |
| diagonal | 8 | −6.212e−29 | 1.409e−30 | 1.665e−15 |

The 20-node Bessel expansion through |m|=20 differs from the 16×41
FFT by ≤3.37e−25 W in summed absolute differences. Using voxel heat
and the modal recoil gives the 40-node stress torque at 2.2R within
2e−36 N m. All three use the same dipoles. The larger continuum
error mainly reflects the absorption deficit. Three grids cannot
establish asymptotic convergence.

上表用同一实验室圆偏振，沿晶格轴和体对角照射，反向波在球心的振幅
比为 i。独立径向解用球对称性从吸收求参考力矩。对两个梯度、两个
方向和三种网格，连续参考差、自身吸收对应的力矩差和非目标功率均
逐级下降，但三个判据分别为 0/12 通过。主要误差来自吸收偏低。
柱贝塞尔展开逐阶求复振幅，权重已经包含方位角积分，截断仍可能漏掉
高阶功率。它与傅里叶采样和表面应力使用同一离散场，不能给出空间
误差界。上述结果都是合成数值对照。
