# Angularly varying dielectric shell / 角向非均匀介质球壳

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
