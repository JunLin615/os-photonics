# Phase-stepped core-radius fit / 相移干涉核半径估计

```js
const run = require("./os_photonics/shellphase.cjs")
const input = {"task":"shellphase",
  "source":"synthetic camera",
  "kind":"synthetic",
  "image":{"source":"synthetic",
  "na":0.8,
  "magnification":20,
  "irradiance_W_m2":1000000,
  "x_m":[-0.000001,-7.5e-7,-5e-7,-2.5e-7,0,2.5e-7,5e-7,7.5e-7,0.000001],
  "y_m":[-0.000001,-7.5e-7,-5e-7,-2.5e-7,0,2.5e-7,5e-7,7.5e-7,0.000001],
  "detector":{"shape":[1,1],
  "center_m":[0,0],
  "pitch_m":[0.000002,0.000002]},
  "sphere":{"wavelength_nm":532,
  "radius_nm":60,
  "core_n":[1.7,0.03],
  "shell_n":[1.3,0.01]}},
  "reference":{"source":"synthetic reference",
  "frequency_per_m":[50000,0],
  "field_sqrt_W_per_m":[[3,0],[0,0]]},
  "core_radii_nm":[28,29,30,31,32,33,34,35,36],
  "gain_sigma":0.02,
  "observations":[{"id":"f0",
  "phase_rad":0,
  "split":"fit",
  "power_W":7.657467987847449e-11,
  "sigma_W":5e-14},{"id":"f1",
  "phase_rad":1.5707963267948966,
  "split":"fit",
  "power_W":4.704738577100637e-11,
  "sigma_W":5e-14},{"id":"f2",
  "phase_rad":3.141592653589793,
  "split":"fit",
  "power_W":1.2147236292164474e-11,
  "sigma_W":5e-14},{"id":"f3",
  "phase_rad":4.71238898038469,
  "split":"fit",
  "power_W":4.167453039963255e-11,
  "sigma_W":5e-14},{"id":"f4",
  "phase_rad":0.7853981633974483,
  "split":"holdout",
  "power_W":6.903909044623272e-11,
  "sigma_W":5e-14},{"id":"f5",
  "phase_rad":3.9269908169872414,
  "split":"holdout",
  "power_W":1.9682825724406216e-11,
  "sigma_W":5e-14}]}
const result = run(input)
console.log(result.status, result.best_core_radius_nm, result.gain, result.holdout_chi2)
```

This is a calibrated, single-active-pixel experiment. Supply a [shellimage](shellimage.md)
request without core_radius_nm or diameter_cells, a known coherent
[interferogram](interferogram.md) reference, sorted candidate core radii in nm and
observations from one stationary acquisition. Hold outer radius, indices, NA, illumination,
reference field, phase zero, polarization, registration and exposure fixed. The two paths
must overlap and stay mutually coherent. There is no extra direct beam. Tilt is in
cycles/m, phase in radians and Jones components in √W/m. Each predicted power integrates
|E + R exp(i(2π f·x + phase))|² over the active rectangle after optional analysis.

单像元实验需输入 shellimage 配置（省略 core_radius_nm 与 diameter_cells）、已知相干参考、
递增内核半径表（nm）和同一稳定采集过程中的观测。固定外半径、折射率、NA、照明、参考场、
相位零点、偏振、位置及曝光。两路光完全重叠且保持互相干，不含额外直通光。
参考光空间频率单位为周/m，相位为 rad，Jones 分量为 √W/m。可选分析器作用于两路光，
再在像元有效矩形内积分。参考光强或相位的独立误差须另做扰动分析。

Use kind synthetic or measured and name the sources of the acquisition, image and reference.
Provide unique frame IDs across fit and holdout. Use calibrated power_W and independent
positive sigma_W in W. A null phase_rad or power_W excludes that frame. For camera counts,
use [pixelcal](pixelcal.md) first, retain exclusions for saturated or missing samples and
separate shared gain from independent noise. Repeated dark, flat and phase offsets may
induce further correlations that this model cannot represent.

标明 synthetic 或 measured 和来源。拟合与留出帧的 ID 全局唯一。功率与独立标准差均用 W。
相位或功率为 null 时排除并保留记录。相机原始计数需先经 pixelcal 等方式标定，
饱和或缺失像元保持排除，共同增益误差与独立噪声分开。重复使用暗场、平场与相位偏差可能
引入本模型未覆盖的其他相关性。

For each candidate, fit one shared gain g = 1 + gain_sigma × t by minimizing

```
χ² = t² + Σfit [(power_W − g × physical_W) / sigma_W]²
```

The scalar least-squares solution has a unit Gaussian penalty on t. The default gain_sigma
is zero (fixed calibration). Nonpositive fitted gains invalidate the profile. The holdout
score sums squared residuals conditional on the fitted gain and radius, without refitting
or propagating their uncertainty. Inspect both scores, signed residuals, fixed_gain_radius_nm,
and the whole profile. A grid minimum alone cannot establish model adequacy.

各候选半径解析拟合一个共享增益，t 具有单位高斯惩罚，gain_sigma 默认为零。增益非正时报告失败。
留出评分固定拟合所得增益和半径，未传播拟合参数不确定度。检查两组评分、有符号残差、
固定增益时的最优半径及整条曲线。最小值不能单独证明模型可靠。

* The weighted fit design must span DC, cosine and sine. After projecting out DC,
  require both singular values above 10⁻⁶ times the DC norm. Missing quadratures yield
  phase_unresolved. No remaining validation frame gives no_holdout. Zero visibility at
  the minimum gives modulation_unresolved. Radial warnings or partial pixels give model_unresolved.
* 多个候选与最小 χ² 差不超过 1 时标记 ambiguous，边界解另有 boundary 标志。
  这是离散灵敏度检查，不保证连续半径的置信区间。无正交分量、无留出帧、无条纹或覆盖不全时
  分别报告 phase_unresolved、no_holdout、modulation_unresolved 或 model_unresolved。
* Multiple radii within Δχ² ≤ 1 give ambiguous. Check boundary even for ambiguous results.
  This grid diagnostic gives no continuous confidence interval. Limit the run to 3–201 radii,
  512 observations and 2 million radius × image-point × base-interval products.

## Synthetic check / 合成检验

Run `node tests/shellphase.cjs`. Source radius 32 nm, gain 1.03, no random noise.
Use a 5×5 Gauss rule on direct coherent intensity with 96 polar intervals to generate
frames independently of the fitted bilinear field integration. Both use the same radial
scattering physics. Four fit phases span quadrature. Two additional phases are withheld.
The following results use the example above, varying one setting at a time.

测试采用内核半径 32 nm、增益 1.03，不叠加随机噪声。生成数据时以 96 个极角积分区间和
5×5 高斯积分直接求相干强度，拟合则使用双线性场积分。两者共用径向散射物理。
四帧拟合，两帧留出。以下均为合成结果，每次改变一项设置。

| setting / 设置 | radius / nm | gain | fit χ² | holdout χ² |
|---|---|---|---|---|
| 9×9, NA 0.80 | 32 | 1.03026 | 2.390 | 0.0579 |
| 3×3 | 33 | 1.02678 | 15.539 | 10.472 |
| 17×17 | 32 | 1.03005 | 2.265 | 0.0045 |
| NA 0.78 | 35 | 1.03038 | 10.311 | 2.210 |

Fixing gain at unity gives 35 nm on the 9×9 grid. Removing π/2 and 3π/2 destroys
phase rank. Equal indices erase sensitivity to the core boundary. Changing both held-out
powers to zero preserves the full fit profile. Inspect diagnostics.interference.coarsening
for changes in signal and cross terms, and diagnostics.image.polar_change separately.
Its scalar detector power comparison excludes the reference wave.

9×9 下固定增益为 1 得到 35 nm。缺失 π/2 和 3π/2 时相位秩不足。核壳折射率相同则无法辨识
分界。将两帧留出功率改为零不影响拟合曲线。分别查看干涉粗化的信号及交叉项变化与
径向模型的极角积分变化，后者的像元功率差不含参考光。
