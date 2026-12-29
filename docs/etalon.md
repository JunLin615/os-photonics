# Finite-band etalon fringes / 有限谱宽与基底条纹

Run `node tests/etalon.cjs` with Node 18+ from the checkout.
在仓库根目录用 Node 18+ 运行上述测试。以下谱线均为合成数据。
The examples use synthetic spectra.

```js
const solve = require('./os_photonics/etalon.cjs')
const stack = {polarization:'s',substrate_n:1.5,substrate_thickness_nm:1e6}
const spectrum = {source:'synthetic',shape:'gaussian',
  center_THz:299792.458/600,fwhm_THz:0.05}
const scan_nm = Array.from({length:41},(_,j) => 1e6+5*j)
const out = solve({task:'etalon',stack,spectrum,scan_nm,samples:96})
console.log(out.sampled_visibility)
console.table(out.rows.map(r => [r.substrate_thickness_nm,r.T,r.frozen.T,r.warnings]))
const two = solve({stack,spectrum:{source:'synthetic',shape:'lines',
  lines:[{frequency_THz:498,weight:1},{frequency_THz:503,weight:2}]}})
console.log(two.rows[0])
```

## Observable / 观测量

Use a [backside](backside.md) stack without coherence or wavelength_nm.
Keep positive normal substrate_thickness_nm, a propagating real substrate,
fixed external angle, s or p polarization and both coating lists. The
optional scan_nm replaces the thickness by each supplied **absolute**
value. Power fractions average over optical frequency for a stationary
source or a full coherent pulse energy measurement. Wedge walk-off,
spatial incoherence, short detection gates and interfrequency beats
inside those gates are excluded.

使用 [backside](backside.md) 膜系，省略 coherence 和 wavelength_nm。
基底法向厚度 substrate_thickness_nm 为正，基底折射率为实数且支持
传播，固定外部入射角和 s 或 p 偏振，可指定双面镀膜。scan_nm 可选，
每个数值均为替代基底厚度的**绝对值**。频率加权功率比例适用于平稳光源
或完整脉冲能量测量。未考虑楔角走离、空间不相干、短时门控及门内拍频。

Supply spectrum.source with the provenance, measurement bandwidth,
calibration and binning assumptions. Use ordinary frequency ν in THz,
λ in vacuum nm and ν = 299792.458/λ. Three explicit choices are supported.

- lines uses positive frequency_THz and positive **integrated** weights,
  normalized by their sum. Omit zero-weight bins. Preserve frequency
  sampling and instrument resolution. A wide unresolved bin represented
  by one line can create spurious coherence.
- gaussian uses a Gaussian spectral power density with standard deviation
  σ = fwhm_THz/√(8 ln 2). The numerical integration covers ±8σ and
  renormalizes the weights. The analytic check uses the full Gaussian.
- uniform uses constant density over center_THz ± fwhm_THz/2.

spectrum.source 应记录来源、测量带宽、标定和分箱假设。使用普通频率 ν
（THz），真空波长 λ（nm），ν = 299792.458/λ。lines 接受正 frequency_THz
与正的**已积分**权重，内部按总和归一。请省略零权重，保留采样与仪器
分辨率信息。把未解析的宽箱当单线可能产生虚假相干。gaussian 指频率
功率密度为高斯形，标准差 σ = fwhm_THz/√(8 ln 2)，数值积分限于 ±8σ
并归一，解析对照采用完整高斯谱。uniform 在中心频率两侧各半个全宽内
密度恒定。

For measured spectral density per nm, integrate over each wavelength bin
first, then convert its representative wavelength to frequency. Equivalently
use Sν = Sλ × 299792.458/ν² with consistent units. Do not apply the Jacobian
again to integrated weights. A spectral instrument function may already
broaden the measured line. A FWHM alone does not identify the line shape.

若实测为每 nm 谱密度，先按波长分箱积分，再换算代表频率。也可按
Sν = Sλ × 299792.458/ν² 换算密度。已经积分的权重不再乘雅可比。
仪器响应可能已展宽谱线。单独的半高全宽无法确定谱形。

## Two evaluations / 两种求法

For every bin recompute both surfaces, substrate phase and attenuation
with coherence = 1. The weighted sum gives R,T,A and the three losses.
Continuous densities use midpoint grids at samples and samples/2
(even 8…4096, default 128). changes gives absolute differences. Discrete
lines use their supplied weights exactly and changes is null.

各频点以 coherence = 1 重算双面、基底相位及衰减，再加权汇总 R,T,A
和三部分损耗。连续谱用 samples 和 samples/2 两组中点网格，samples
为 8 至 4096 的偶数，默认 128。changes 表示绝对差。分立谱直接按
给定权重求和，changes 为 null。

Independently freeze the optical constants and coating amplitudes at the
center frequency ν₀ (weighted mean for lines). With d in nm and internal
substrate angle θ, let τ = 2 n d cos θ / 299792.458 ps. This phase delay
at common planes gives a frozen free spectral range 1/τ in THz. Let g be
the reverse-front and rear amplitude reflection product times single-pass
power attenuation and exp(i 2πν₀τ). With T₀ the uniform-phase transmission,

独立对照将光学常数与镀膜振幅固定在中心频率 ν₀（分立谱取加权均值）。
d 以 nm 计，θ 为基底内部角，τ = 2 n d cos θ / 299792.458 ps 为固定
参考面间的往返相位延迟。冻结模型自由光谱范围为 1/τ THz。g 为前膜
反向反射振幅与后膜反射振幅的乘积，再乘单程功率衰减和 exp(i 2πν₀τ)。
T₀ 为均匀相位平均透射率。

```text
γ_m = ⟨exp(i 2π (ν−ν₀) m τ)⟩
T_frozen = T₀ [1 + 2 Re Σ g^m γ_m]           m = 1…terms
tail_bound = 2 T₀ |g|^(terms+1) / (1−|g|)
γ_m (Gaussian) = exp(−(2π σ m τ)²/2)
γ_m (uniform) = sin(π FWHM m τ)/(π FWHM m τ)
```

The bound covers only truncation of the frozen return series. terms
defaults to 16 (1…256). A wrapped-Cauchy phase in backside has moments
μ^m. Gaussian moments instead obey γ_m = γ₁^(m²). A frequency comb may
recover full contrast at nonzero delay. Equal lines separated by the
free spectral range transmit resonantly together in this uncoated example.

此界仅适用于冻结往返级数的截断，terms 默认 16（1…256）。
backside 的圆周柯西相位模型各阶矩为 μ^m，而高斯谱 γ_m = γ₁^(m²)。
梳状谱在非零延迟处也可恢复相干。本例中相隔自由光谱范围的等强谱线
能同时谐振透射。

At 1 mm, Gaussian FWHM 0.05 THz gives γ₁ ≈ 0.41018 and T ≈ 0.953451.
At 1 mm + 100 nm, T ≈ 0.892876. The two-point sampled visibility
(max T − min T)/(max T + min T) is 0.03281. Its value depends on the
scan grid. A uniform spectrum of width one free spectral range gives
12/13. Tests also compare both polarizations against [pulse](pulse.md)
integrated energies on an evenly spaced line list. Convert ν to rad/fs
with 2πν/1000 and use squared complex pulse-bin magnitudes for weights.
The comparison does not require a resolved time profile.

在 1 mm 基底上，0.05 THz 全宽高斯谱的 γ₁ 约 0.41018、T 约 0.953451。
厚度增加 100 nm 后 T 约 0.892876。两点采样可见度
(max T − min T)/(max T + min T) 为 0.03281，取决于扫描网格。宽度为
一个自由光谱范围的均匀谱给出 12/13。测试还将等间距谱线与
[pulse](pulse.md) 的两种偏振积分能量核对。频率用 2πν/1000 转成
rad/fs，权重为各频点复振幅模方。此能量对照不要求时域轮廓已解析。

Review frequency_grid, return_tail, frozen_disagreement and balance
warnings against the absolute tolerance (default 1e−6). A discrepancy
can arise from real dispersion or coating phase changes even when the
direct integral is accurate. Refine the spectral and thickness grids
separately. Commensurate grids can miss narrow resonances.

按绝对容差 tolerance（默认 1e−6）检查频率网格、级数尾项、冻结模型
偏差和能量平衡警告。即使直接积分准确，材料色散或镀膜相位变化仍可能
引起冻结模型偏差。应分别加密谱网格与厚度网格，整比采样可能漏掉窄峰。
