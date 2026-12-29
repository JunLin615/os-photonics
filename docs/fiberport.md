# Vector HE11 port projections / 矢量光纤端口投影

```js
const fiberport=require('./os_photonics/fiberport.cjs');
const grid=x=>Array.from({length:8},()=>Array(12).fill([x,0]));
const input={wavelength_nm:1550,n_core:1.8,n_clad:1,radius_nm:350,
  focus:{na:0.9,n:1,focal_length_nm:10000,ex:grid(1),ey:grid(0)}};
const r=fiberport(input);
console.log(r.pupil_W,r.fine.forward,r.forward_to_pupil,r.backward_to_pupil,r.forward_delta);
for (const tilt_xy of [[0.25,0],[0,0.25]]) {
  const trial=fiberport({...input,tilt_xy,max_relative_drop:0.05});
  console.log(tilt_xy,trial.alignment);
}
```

## English

Use the [fiberhe](fiberhe.md) step-index fiber at one wavelength with
either a [focus](focus.md) pupil or weighted plane samples. Both x and y
linear HE11 members are solved. The forward electric field is real
positive on its axis at the center. The reverse basis preserves transverse
E and reverses transverse H. For exp(−iωt) and unit-watt modal fields,

    a± = ∫ (E × Hm* ± Em* × H)·z dA / 4 .

forward and backward hold the x,y complex amplitudes in √W. The
corresponding powers sum the squared magnitudes within each direction.
For actual total tangential fields in a uniform fiber, these are port
projections. A field prescribed in another medium generally fails the
full boundary conditions. In particular, projecting a focus assumes that
trace on the fiber plane. The backward component is not a calculated
Fresnel reflection. Ratios to pupil power need not be efficiencies bounded
by unity. A physical entrance problem also needs reflected and radiation
channels. The scalar [fiberlaunch](fiberlaunch.md) has different inputs.

### Weighted trace

Provide source and samples, at most 16384 entries. Each uses point_nm
[x,y] relative to the fiber axis, positive weight_nm2 and E_V_m, H_A_m
arrays of peak phasors [real,imaginary] with at least the two transverse
components in order. Use area quadrature including the Jacobian, with
separate samples either side of the core boundary. The reference is the
common sample plane. Input H is mandatory. input_net_W integrates signed
Poynting flux. modal_window_W integrates each basis on that same grid.
Deviation from 1 W reveals missed tails or quadrature error. The code
does not renormalize cropped modes. unassigned_net_W is input net power
minus signed projected power. It may include truncation and interference
and cannot be assigned directly to absorption or radiation.

### Focus pupil

Supply focus without nested wavelength or points, up to 8192 pixels.
center_nm=[x,y,z] locates the fiber center and plane relative to the focus.
The transverse mode traces have angular orders zero and two. For one
order l, let F be the radial Bessel factor normalized to 1 at the core
radius. With q the transverse ray wavenumber times radius, put
B = F′(1) J_l(q) − q J_l′(q). The dimensionless integrals of
ρ F(ρ) J_l(qρ) are B/(q²−u²) inside and −B/(q²+w²) outside,
using the corresponding one-sided slope. Evaluate the removable q=u
limit by differentiation. Multiply by 2πa² and the angular factor
(−i)^l. Thus the cladding extends to infinity. q is limited to 120.

coarse uses the focus rays at pixel centers, including its −i phase and
aplanatic rotation. fine subdivides each angular pixel twice along both
axes at unchanged complex pupil values. Inspect forward_delta and vary
sampling. phase_sampling_warning only tests the center in focus.
The synthetic example has pupil power 3.37734×10⁻¹³ W and projected
forward and backward ratios 0.78105 and 0.02822. The forward ratio
changes by 0.00413 under angular refinement. Run node tests/fiberport.cjs
for independent real-space quadrature with displacement and complex
cross-polarization and a known bidirectional superposition.

## 中文

沿用 fiberhe 的圆形阶跃光纤，同时求 x 和 y 两个正交线偏振 HE11 模。
按上式积分，反向基保持横向电场并反转横向磁场。forward 和 backward
分别给出两偏振的复振幅，单位 √W。已知均匀光纤内总切向场时可作端口分解。
若指定另一介质中的焦场，则仅作给定端面场近似。后向分量不能视为端面反射，
投影功率与入瞳功率之比也不能直接作为物理耦合效率。

可提供 source 和至多 16384 个 samples。每点给出相对纤轴的 point_nm、
含雅可比的面积权重 weight_nm2 和横向复峰值场 E_V_m、H_A_m。务必在
芯包界面两侧分别积分。modal_window_W 与 1 W 的偏差反映截断或离散误差，
不按窗口重新归一。unassigned_net_W 为有符号余量，不能直接解释为损耗。

也可提供至多 8192 个像元的 focus 入瞳，顶层 center_nm 表示纤轴中心和
端面相对焦点的三维位置。按上式对零阶和二阶角谐波作全空间解析径向积分。
coarse 对应原始像元中心，fine 在两角方向各细分两份。示例入瞳功率
3.37734×10⁻¹³ W，前后向投影比例为 0.78105 和 0.02822，角积分加密
令前向比例变化 0.00413。测试覆盖双向已知叠加场和独立焦场面积积分。

## Tilt and displacement / 倾斜和位移

For focus only, tilt_xy = [tx,ty] gives **direction cosines** of the fiber
axis in lab coordinates, with positive longitudinal component. The plane
pivots at center_nm in lab coordinates. The mode axes rotate by the shortest
rotation taking +z into the fiber axis. Rotate each ray and both complete
field vectors into this frame before taking transverse components. The
Debye weights remain in the original pupil coordinates. Translation phase
is k times the lab ray dotted with center_nm. Nonzero tilt requires
tx² + ty² + (NA/n)² < 1 so the full pupil illuminates the front face.
The independently sampled trace option expects fields already in local
coordinates. The prescribed-field entrance approximation still applies.

Set max_relative_drop in [0,1) to compare this pose against zero offset,
zero tilt with the same pupil. relative_drop is one minus the ratio of
summed forward projected powers. Negative means improvement. This tests
one pose, with no assumption of monotonic loss or optimal centering.
drop_drift is the absolute coarse to fine change of this relative drop.
Status is within or outside, and unresolved if the distance to the target
is at most drop_drift or the center has a phase sampling warning. Also
unresolved with null drop if either centered forward ratio to pupil power
is at most 10⁻¹⁴ or no larger than the absolute centered refinement change.
These tests are sampling diagnostics. They cannot bound aliasing or
the effect of missing facet scattering.

For the synthetic x-polarized example above the two tilts give 5.583% and
4.570% drops. Increasing the input grid from 8×12 to 32×48 gives 5.643%
and 4.631%, preserving opposite decisions at 5%. The tilted, displaced
complex-pupil test integrates E and H on the rotated physical disk
independently of the angular transform.

仅 focus 支持 tilt_xy，给出纤轴在实验室坐标下的两个方向余弦，
轴向分量取正。端面绕实验室坐标 center_nm 旋转，模式基按从 +z
到纤轴的最小旋转确定。对每条光线的方向、电场和磁场做完整旋转，
保留原入瞳权重与中心平移相位。非零倾角要求 tx² + ty² + (NA/n)² < 1，
避免背入射。samples 则直接采用端面局部坐标。仍采用给定场近似。

可选 max_relative_drop 取 [0,1) 内数值。以同一入瞳零偏移零倾角为基准，
relative_drop 为前向两偏振投影总功率的相对降幅，负值表示改善。
每次只判定一个姿态，不假定中心最优或单调。若距限值不超过粗细网格降幅差
drop_drift，或中心相位采样告警，返回 unresolved。若任一基准投影比
不超过 10⁻¹⁴ 或其加密绝对变化量，降幅同时返回 null。该诊断不能界定混叠
或遗漏端面散射引入的误差。上述合成例沿 x、y 倾斜分别下降 5.583%、
4.570%，改用 32×48 入瞳后为 5.643%、4.631%，在 5% 限值两侧。
测试另以倾斜及偏移圆盘上的实空间电磁场独立积分核验复振幅。
