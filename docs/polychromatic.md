# Incoherent spectral imaging / 多谱线非相干成像

```python
from os_photonics import solve
zero = [0]*5
case = dict(task="polychromatic", source="synthetic",
            x_m=[-2,-1,0,1,2], y_m=[-1,0,1],
            frequencies_per_m=[[0,0],[0.25,0]],
            detector=dict(shape=[1,2], center_m=[0,0], pitch_m=[2,2]),
            lines=[
                dict(source="blue", wavelength_nm=450, power_W=1,
                     psf_per_m2=[zero,[0,1,0,0,0],zero]),
                dict(source="red", wavelength_nm=650, power_W=1,
                     psf_per_m2=[zero,[0,0,0,1,0],zero])])
out = solve(case)["result"]
print(out["otf"]["samples"][1]["mtf"])  # approximately 0
print(out["detector"]["pixel_W"])      # [[1, 1]]
```

The synthetic metre-scale grid makes the arithmetic visible. For the sampled
trapezoidal transform at 0.25 cycles/m the two displaced unit masses contribute
+i and −i. Average the **complex** transfer using captured powers before taking
the magnitude. Averaging monochromatic MTFs would give one. The detector uses
a bilinear interpolant between nodes. Its two active pixels cover the whole grid.

## Inputs and normalization

Use mutually incoherent lines, or an exposure that averages away all cross terms.
Specify common increasing bench x_m,y_m in metres on one physical image plane.
Matrices are indexed [y][x]. Give each line a source, vacuum wavelength_nm and
positive power_W reaching the entire image plane, including throughput losses.
For spectral densities first integrate over the corresponding bin. No photon
conversion, spectral response or material throughput is inferred.

Each line accepts either a unit-full-plane psf_per_m2 array or a pupil object with
[PSF](psf.md) parameters. The common axes, bench frame, source and wavelength
are supplied to the pupil calculation. To reuse a solved PSF use
`dict(psf_result, power_W=watts)` as the line. Explicit axes must match exactly.
Missing image samples are rejected. Align origins and axes before calling.
Supply OPD relative to the same physical plane, including any chromatic defocus
or tilt. The kernel does not propagate between best-focus planes. Varying
focal length alone changes the Fourier scale without inserting defocus.

Irradiance in W/m² equals Σ Pᵢ hᵢ. The returned psf divides this by total watts.
No line is renormalized to its sampled window. Each window_W uses trapezoidal
weights. Signed remaining_W includes truncation and integration errors. An
excess_integral flags a window above unity by more than 1e−12. Inspect each
line separately. A deficit in one can mask an excess in another. The reported
peak is the first sampled maximum in row-major order, null for a dark window.

Optional detector geometry and frequencies_per_m invoke [detector](detector.md)
and [OTF](otf.md) on the combined psf. The latter requires positive window power
and normalizes to that power. Use phase_floor to control the phase null threshold.
The step limit uses half the reciprocal of each largest axis gap. It cannot
guarantee alias-free data. Focal undersampling is unknown for raw matrices without
diagnostics. Inspect edge weights, missing pupil samples, step limits and convergence
under independent window, pupil, focal grid and spectral refinement.

## 输入与归一化

示例使用米级合成网格以便手算。两个错位单位质量在 0.25 周期/米处的采样变换分别为 +i 和 −i。
应用窗口内功率加权复传递函数后再取模，直接平均单色 MTF 会误得一。探测器按双线性插值积分，
示例的两个有效像元覆盖整个窗口。

各谱线互不相干，或曝光足够长以平均掉拍频项。统一使用同一物理像面的递增实验室坐标 x_m、
y_m，矩阵按 [y][x] 排列。每条线给出来源、真空波长 nm 及计入透过损失后到达整个像面的正功率 W。
谱密度须先按区间积分。未推断光子转换、探测器光谱响应或材料透过率。

每条线提供以全平面归一的 psf_per_m2 或 pupil 参数，两者择一。后者按 [PSF](psf.md)
计算，自动填入共同坐标、bench 坐标系及谱线来源和波长。已有 PSF 结果可加 power_W 后传入。
显式坐标须完全相同，焦面缺失值会报错。须事先对齐原点和坐标轴。光程差应相对共同物理像面，
含色差导致的离焦或倾斜。内核不会将各自最佳焦面传播到共同平面。只改焦距会改变傅里叶尺度，
不能自动补入离焦。

辐照度为各线功率乘对应 PSF 后求和，单位 W/m²。除以总功率得复合 psf。各谱线保留梯形积分的
窗口功率和有符号剩余量，后者含截断及积分误差。若积分超过一达 1e−12 以上则标记异常。
请逐线检查，避免误差抵消。峰位取按行扫描的首个最大值，全暗时为空。

可选 detector 几何与 frequencies_per_m 分别调用探测器和 OTF。后者要求窗口功率为正，
按实际窗口功率归一，phase_floor 控制相位置空阈值。步长限制为各轴最大间隔倒数的一半，
不能保证无混叠。无诊断的原始矩阵无法判断焦面欠采样。应核对边界权重、缺测瞳点，
并分别扩大窗口、细化光瞳、焦面和光谱采样。
