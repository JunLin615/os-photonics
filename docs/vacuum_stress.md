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
