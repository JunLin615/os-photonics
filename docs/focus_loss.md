# Focus through absorbing layers / 有损分层聚焦

~~~sh
python -I -m os_photonics --python-example focus_loss | python -I -m os_photonics.focus_loss
~~~

~~~python
from os_photonics.focus_loss import solve
from os_photonics.utilities import guide
case = guide("focus_loss")["example"]
print(solve(**case))
~~~

Requires NumPy. Supply source provenance and a single vacuum wavelength_nm.
Use planar, nonmagnetic support_layers in order from the front host_n
(default 1, z≥0) toward the incident rear_n objective at z=−Σ thickness_nm.
Both exterior indices are positive real. Each layer uses positive real
n or [n,κ] with κ≥0 in the transverse plane and optional n_z along the
normal (defaults to n). The optic axis stays normal. Use exp(−iωt).
The uniform glass_pupil has constant angular amplitude between inner_na
(default 0) and na in the rear medium. Specify total power_W. Supply
a unit complex Cartesian jones pair as [[Re x,Im x],[Re y,Im y]].
Rotate radial polarization into the meridian of each incident ray.
Phases coincide at origin_xy_nm (default [0,0]) on the rear face.

从后侧透明物镜入射，沿 +z 传播。按前端到后端顺序给各层厚度和横向、轴向折射率。
均匀环形入瞳，后表面指定相位原点。near_nm 为层内 [x,y,z] 探针列表，
单位 nm，按深度左闭右开，即界面归后侧层。仅计算平面层背景，不含有限散射体、
热反馈、涡旋或非均匀入瞳。不能把这里的吸收直接加到透明支撑的散射结果上。

For each transverse wave number, start with the outgoing or decaying
front wave. Transfer tangential electric and magnetic fields backward,
factoring out exponential growth. Scale to the imposed incoming wave at
the rear. Net z flux differences give absorbed_W per layer in input order.
Angular powers add by plane orthogonality over the entire transverse
plane. reflected_W returns to the objective side and transmitted_W
leaves the front face. Roundoff, including tiny negative differences,
is retained. At near_nm probes integrate the complex fields coherently.
E and Z0H are peak phasors divided by √(2 Z0 reference_W_m2), with
Z0 the vacuum impedance and reference_W_m2 = power_W / (λ₀/rear_n)² in SI.
density_W_m3 uses k₀ reference_W_m2 times the sum of Im(nᵢ²)|Eᵢ|².
poynting_W_m2 is the time-averaged flux vector.

逐角求解复场，吸收参与传播和回返。各层吸收为无限横截面净功率之差，
保留浮点舍入，局部热密度由相干总场直接计算。E 和 Z0H 分别为归一化电场和
真空波阻抗乘磁场。全平面功率无需对稀疏探针求和。

Use radial (4–128 Gauss nodes per light-line interval, default 10)
and azimuth (6–512 equally spaced angles, default 16). The returned
solution doubles both. radial_change and azimuth_change compare one
refinement at a time, taking the maximum absolute power fraction change
and normalized six-field Euclidean change across probes. The latter
angular check also shifts the azimuth grid. If either exceeds tolerance
(default 1e−6), or balance error exceeds that fraction, status is
quadrature_unresolved. These indicators can miss narrow resonances and
aliasing. Check further refinements for thick layers and distant points.
径向、方位分别加密，与归一化功率平衡一同检查。变化量不是误差上界。
厚层、远轴探针、窄共振需独立加密。

Run `python -I tests/focus_loss.py` with Node.js and NumPy.
The synthetic 532 nm, 1 mW example dissipates about 387.58 µW.
Independent checks include Berreman angular integration on either side
of critical incidence, local flux divergence and transparent empty
fields from array_patch. 合成案例分别核对临界角两侧、局部能流散度和透明极限。
没有实测标定。

For TM with U = Z0 H, use the outgoing ratio J/U = w / host_n²,
w the front longitudinal wave number divided by k₀. Transmission
amplitude in electric units is U / host_n. Recompute older immersed
front results from before #2221 was fixed, even for a closed ledger.
前端浸没时，旧版即使功率闭合也可能有虚假反射，需重算。
