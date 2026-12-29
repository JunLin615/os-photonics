# Pixel calibration / 逐像元标定

```python
from os_photonics import solve
prediction = dict(task="detector", source="synthetic PSF", shape=[1,1],
                  center_m=[0,0], pitch_m=[1e-5,1e-5], power_W=5e-10,
                  psf=dict(x_m=[-5e-6,5e-6], y_m=[-5e-6,5e-6],
                           psf_per_m2=[[1e10,1e10],[1e10,1e10]]))
cal = dict(source="synthetic maps", kind="synthetic", instrument="cam",
           exposure_s=0.01, wavelength_nm=532, dark_id="dark", flat_id="flat",
           dark_DN=[[10]], dark_sigma_DN=[[1]], flat_DN=[[110]], flat_sigma_DN=[[2]],
           flat_W_m2=10, flat_sigma_W_m2=0.1, read_sigma_DN=[[1]],
           electrons_per_DN=[[2]], saturation_DN=[[255]])
obs = dict(id="blind", source="generated frame", kind="synthetic",
           split="holdout", raw_DN=[[60]])
request = dict(task="pixelcal", prediction=prediction, calibration=cal, observations=[obs])
result = solve(request)["result"]
print(result["frames"][0]["pixels"][0][0])
```

## Inputs and registration

Supply a [detector](detector.md) request, its result, or the detector result
from [scatterimage](scatterimage.md) or [polychromatic](polychromatic.md).
For a supplied result use shape, center_m, pitch_m, active_m, source,
pixel_W and pixel_coverage. Only use predictions matched to the calibrated
spectral response. Broadband calibration cannot be inferred from one wavelength.
Preserve the original optical sampling and status diagnostics when comparing
models. A pixel may have full coverage even with an undersampled optical model.

All maps use the same [row y][column x] ordering, increasing along +y and +x.
The array center and [x,y] pitch are in metres. Output x_m and y_m locate
pixel centers. Each active rectangle is centered within its pitch cell.
Irradiance is averaged over the active area A, excluding gaps. No coordinate
interpolation, image alignment or normalization by total image power occurs.
Optional shape, center_m, pitch_m and active_m on calibration or observations
must exactly match the prediction. Check registration before import.

Use one instrument, optical band, gain setting, temperature and exposure per
request. Declare instrument, nominal vacuum wavelength_nm and exposure_s on
calibration. These apply to every frame. If repeated on observations they
must agree. Each calibration and observation declares a source and kind
(measured or synthetic). Give dark, flat and individual raw frames distinct
acquisition identifiers. Split observations into fit and holdout before
analysis. Replaying the same frame under new IDs cannot be detected.
The kernel evaluates a fixed prediction. It does not estimate calibration
or update parameters from observations. Keep the holdout outside any fit.

## Signal and uncertainty

DN denotes digital numbers. D and F are dark_DN and flat_DN calibration
means including offset. Supply dark_sigma_DN and flat_sigma_DN as standard
uncertainties of the independent means, including their finite acquisition
noise. G = flat_W_m2 is the known uniform irradiance on the sensor with
shared absolute standard uncertainty flat_sigma_W_m2. No per-frame flat
renormalization is performed. Each raw_DN value Y is a single exposure.
For calibrated means, a matching exposure time cancels from the ratio.

```text
r = (Y − D)/(F − D)
irradiance_W_m2 = G r
power_W = A G r
predicted_DN = D + (F − D) pixel_W / (A G)
var_Y = read_sigma_DN² + max(0,Y − D)/electrons_per_DN
s² = [A G/(F − D)]² [var_Y + (r − 1)² σD² + r² σF²]
u = A r σG
```

The second term of var_Y approximates photoelectron shot variance in DN².
Supply positive read_sigma_DN including any independent electronic noise.
The signed power estimate is preserved below dark. The shared dark estimate
in numerator and denominator gives the factor r−1. The independent pixel
standard uncertainty is s and common_loading_W is u. Within a frame use
C = diag(s²) + u uᵀ. Marginal sigma_W is √Cᵢᵢ. Sum variance is Σs²+(Σu)².
For residuals measurement minus prediction, chi2 is the quadratic form
with C⁻¹ over usable pixels. The example returns 5 W/m² ± 0.5244 W/m²
and 0.5 nW ± 0.05244 nW (one standard uncertainty).

This first-order model assumes independent calibration means and independent
pixel noise except for the common irradiance standard. Reused calibration
maps also correlate frames. The kernel reports separate frame scores without
pooling them. No optical model uncertainty, interpixel coupling, gain drift,
nonlinearity or uncertainty in active area is propagated. Small positive
flat spans or low counts can invalidate linearized Gaussian interpretation.

## Missing data and saturation

Use null for missing samples. Missing calibration, saturated calibration,
nonpositive F−D, missing readings, raw counts at or above saturation_DN
and incomplete predicted coverage exclude a pixel. Every applicable reason
is retained. A predicted saturation flag remains available for model checks.
No missing power is replaced with zero. usable_power_W and usable_sigma_W
refer to the common valid support only and are null when empty. active_W
and active_sigma_W require all pixels. Use the original input with the
result to retain calibration maps and raw counts. Run `node tests/pixelcal.cjs`
for synthetic checks including independent holdouts and common errors.

## 输入、误差与缺测

prediction 可用 detector 请求或输出，也可接 scatterimage、polychromatic 的 detector
结果。预测必须匹配标定波段，单波长数据不能自动推断宽带响应。保留光学采样诊断，
覆盖完整仍可能欠采样。各图按 [y 行][x 列] 排列，沿 +y、+x 递增，原点、节距与
感光尺寸均按探测器米制坐标。返回 x_m、y_m 为像元中心。辐照度为有效感光面积 A
上的平均值，不含间隙。输入应预先配准，不进行空间重采样或全图功率归一化。
若标定或观测重复声明几何参数，须与预测完全一致。

同一次请求共用仪器、光谱、增益、温度和曝光条件。标定声明仪器、名义真空波长 nm、
曝光秒数、来源与类别 measured 或 synthetic。每帧保留来源、类别、唯一编号以及
fit 或 holdout。暗场、平场与原始帧不得共用编号。改名复用无法自动识别。
这里对固定预测逐帧校验，不用观测更新标定或模型。外部拟合应隔离留出帧。

上式 D、F 是含偏置的独立暗场、平场均值，单位 DN。σD、σF 是均值的标准不确定度，
应含采集噪声。G 是均匀平场的已知辐照度，σG 为所有像元共用的标准不确定度，单位均为
W/m²。Y 为单次曝光读数。相同曝光时长在比值中约掉。读出噪声和按电子数估计的散粒噪声
只影响误差，低于暗场时仍保留有符号功率。分子、分母共用暗场，故导数含 r−1。

独立标准误 s 和共用载荷 u 决定单帧协方差 C。像元标准误取对角线平方根，总和方差
为 Σs²+(Σu)²。chi2 以测量减预测为残差，按 C 的逆矩阵加权。示例恢复 5±0.5244 W/m²，
对应 0.5±0.05244 nW。上述均为一倍标准不确定度。重复使用标定图还会造成跨帧相关，
故仅给逐帧分数。未传播光学模型、像元串扰、漂移、非线性或面积误差。
平场信号很弱或计数很少时，一阶高斯近似可能失效。

缺测填 null。标定缺失或饱和、平场减暗场非正、读数缺失或达到饱和阈值、预测覆盖不全
均排除该像元并记录原因。预测本身达到饱和时另给标记。usable_power_W 只含共同有效区域，
无可用像元时为空。active_W 及其不确定度仅在全图有效时给出。请随结果保存输入与原始图。
