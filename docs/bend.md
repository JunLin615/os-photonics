# Scalar beam propagation through varying guides / 变截面波导标量光束传播

```js
const bend = require('./os_photonics/bend.cjs');
const core = offset => Array.from({length:15},(_,j) =>
  Array.from({length:15},(_,i) => Math.hypot(i-7-offset,j-7)<4 ? 1.47 : 1.45));
const r = bend({wavelength_nm:1000,n_clad:1.45,spacing_nm:500,max_step_nm:500,
  slices:[{z_nm:0,index_grid:core(0)},{z_nm:50000,index_grid:core(1)}],refine:true});
console.log([r.overlap_fraction,r.refined.overlap_fraction,r.energy_residual,r.diagnostics]);
```

The synthetic example interpolates **permittivity** between two displaced
cores, as in [taper](taper.md). Its overlap power changes from 0.9722611
to 0.9722624 on halving the longitudinal step. This compares two integrations
of the same interpolant. It cannot resolve a real curved core from its endpoints.
Sample the intended trajectory at more slices, enlarge the transverse window
and refine the index grid separately.

合成算例与 taper 一样在偏移纤芯截面间插值介电常数。纵向步长减半，
重叠功率从 0.9722611 变为 0.9722624。两次积分共用同一插值，无法从两端
确定实际弯曲轨迹。需沿目标路径增加截面、扩大窗口并独立加密折射率网格。

## Fields and propagation / 场与传播

Use [channel](channel.md) grid conventions (rows +y, columns +x, equal
spacing_nm, origin at center) and slices in strictly increasing z_nm.
Each index_grid is real with n ≥ n_clad and (1 − n_clad²/n²)/2 ≤ 0.05.
The default launch and receiver are the respective endpoint fundamental
modes, subject to channel's grid, rim and convergence requirements.
Override either with `incident` or `target`, a matching grid of complex
[real,imaginary] samples. This also allows propagation in a uniform medium.
Both fields are normalized separately so that the sum of squared moduli
equals one, equivalent to including a factor of grid spacing in a unit
power wave. No absolute incident wattage is inferred.

沿用 channel 共用网格，行向 +y，列向 +x，等间距，中心为原点。z_nm
严格递增。实折射率不低于包层，弱导参数不超过 0.05。默认用两端基模，
须满足 channel 的网格、边缘和收敛要求。可用 incident 和 target 两个
同尺寸复数网格分别替代输入或接收模式，适用于均匀介质。两端各自按模方和
为 1 归一，等价于单位功率波乘网格间距，不推断绝对瓦数。

Write the co-polarized scalar field as U exp(iβ(z−z₀)−iωt),
β = k n_clad, k = 2π/λ₀. The forward paraxial equation in nm is

    ∂z U = i [∇⊥² + k²(n² − n_clad²)] U / (2β) − α U.

Each step samples the potential at the midpoint, applies half of the
index phase and attenuation, advances each commuting transverse second
difference by Crank–Nicolson and applies the other half. Propagation retains
the full grid including radiation inside the window. `envelope` and
`overlap_amplitude` = Σ conj(target) U omit `carrier_phase_rad`.
`overlap_fraction` refers to launched power. There is no renormalization
after absorption. Strong bends, large angles, abrupt reflections, vector
polarization changes and absolute bend loss require separate validation.

采用上述同偏振近轴方程，真空波长和长度用 nm。每步中点取势，折射率相位和
衰减分两半施加，中间按两个方向分别用 Crank–Nicolson 推进衍射。保留窗口内
辐射场。输出包络和接收场共轭内积均省略载波相位。重叠功率相对入射归一，
吸收后不重新归一。强弯曲、大角度、突变反射、矢量偏振与绝对弯曲损耗需另行验证。

## Boundary and error checks / 边界与误差

Exterior samples are zero. Optional `absorber_cells` = m and
`edge_attenuation_per_nm` = α₀ must both be positive to enable a sponge.
At distance d cells from the outermost sample, α = α₀ max(0,1−d/m)².
This amplitude sink can reflect and can attenuate guided tails.
`absorbed_fraction` integrates the power removed by each half-step.
`energy_residual` checks output + sink − initial. Vary window, width
and strength independently. Default zero absorption leaves reflecting edges.
`max_edge_fraction` samples the outermost ring relative to input power.

外部采样值为零，默认边缘反射。可同时指定吸收层格数和边缘振幅衰减系数，
采用上述二次剖面。该层仍可能反射或吸收导模尾场。逐半步累计吸收，
检查输出加吸收减初始功率。边缘功率记录最外圈相对入射功率的最大值。
应独立改变窗口、吸收层宽度和强度。

`refine:true` doubles each interval's step count and compares complex
envelopes in ℓ². Check max_potential_step_rad and max_diffraction_r =
max Δz/(4βh²). max_rms_kh uses the discrete gradient including exterior
edges normalized by the current field norm. Divide by βh for the transverse
ratio. Small values support sampling and paraxiality but cannot exclude
aliasing. Refinement differences are diagnostics only.

refine 将每段步数加倍并比较复包络。检查势相移、衍射步长系数以及含外边界的
离散梯度与当前场范数之比。该比值除以 βh 可提示近轴适用性，小值仍不能
排除混叠。差分诊断不能替代误差上界。

Run `node tests/bend.cjs`. Independent checks include a rectangular sine
eigenfield and a straight guide eigenphase. At one Rayleigh length in
uniform material, halving the transverse pitch from 500 to 250 nm improves
overlap with the analytic Gaussian from 0.999687 to 0.999980. At three
Rayleigh lengths, widening the grid from 25 to 49 samples at 500 nm
reduces artificial absorption from 18.15% to 0.019% for a four-cell sponge
with α₀ = 0.0004 nm⁻¹. These are synthetic numerical checks.

合成检验含矩形正弦本征场、直波导相位和均匀介质高斯束解析解。传播三个
瑞利长度时扩大窗口让边缘吸收从 18.15% 降至 0.019%，不可当成器件损耗。
