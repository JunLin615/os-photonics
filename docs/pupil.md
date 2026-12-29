# A coherent beam on a film stack · 相干光束与膜系

Run `node tests/pupil.cjs` in a checkout. The synthetic two-angle field
below gives R ≈ 0.098406, T ≈ 0.453490 and A ≈ 0.448104.
在仓库根目录运行上述测试。下例为两个角度的合成光场，反射、透射及有限
膜层吸收功率占比分别约为 0.098406、0.453490 和 0.448104。

```js
const pupil = require('./os_photonics/pupil.cjs');
const phase = i => -2*Math.PI*i/5;
const ex = [Array.from({length:5}, (_,i) =>
  [1+Math.cos(phase(i)), Math.sin(phase(i))])];
const ey = [ex[0].map(() => [0,0])];
const result = pupil({
  wavelength_nm:600, dx_nm:200, dy_nm:300, ex, ey,
  substrate_n:[1.5,0.01], layers:[{n:[2,0.3],thickness_nm:110}]
});
console.log(result);
```

## Model

Use the [isotropic film](../README.md) stack in incidence order, with
vacuum wavelength and physical thicknesses in nm, nonmagnetic passive
indices and real incident index (default 1). The fields determine angle
and polarization. Do not pass angle_deg or polarization. The incident
half-space is on the −z side, the substrate on the +z side. Assume
exp(−iωt), a laterally uniform stack and one coherent wavelength.

Supply peak incident tangential electric field in V/m at the entrance,
with the same periodic grid as [waves](waves.md). Write each ex and ey
sample as [real,imaginary]. Row j, column i is at (i dx_nm,j dy_nm).
Both axes must have 1–64 samples. This small-grid reference uses separable
direct DFTs. Positive Fourier phase means positive in-plane wavevector.
Even-length Nyquist orders use the negative sign.

For each propagating incident bin, project onto unit p parallel to the
in-plane wavevector and s = ẑ × p (p = +x at normal incidence). Apply
the two scalar film responses in this fixed tangential basis. Let ρ be
the transverse wavevector magnitude divided by k₀, and q = kz/k₀ on the
outgoing branch in each medium. The reflected longitudinal component is
+ρ E_p/q_incident, the transmitted component −ρ E_p/q_exit. The inverse
transform preserves interference and reconstructs ex, ey and ez in
reflected at the entrance and transmitted at the exit. Both are in the
same laboratory coordinates. The returned reflection excludes the
incident field. The substrate field can be evanescent.

## Normal flux and limitations

Orthogonal Fourier orders add in normal power integrated over a period.
For each bin use admittances Y_p = n²/q and Y_s = q. Sum Re(Y)|E|²
over both polarizations and all orders, then multiply by the cell area
in m² and divide by 2Z₀ (Z₀ ≈ 376.730313 Ω). input_power_w uses this
normalization. R and T are outgoing fractions. T includes any subsequent
substrate loss. layer_A is the incident-flux-weighted absorption fraction
for each finite layer, A its sum. balance_error = 1−R−T−A checks numerical
closure. The layer fractions do not specify a spatial heat map.

A zero input or incident evanescent or grazing content is unsupported.
To suppress roundoff at singular orders, bins contributing at most
10⁻²⁶ of total transverse squared field are omitted. Inspect
dropped_transverse_fraction, nyquist_power_fraction, max_angle_deg and
distinct_angles. The omitted transverse fraction cannot bound p power
near grazing. Exact layer or substrate cutoff is unsupported. Increase
grid extent and refine pitch separately to test periodic images and
aliasing. Keep inputs and diagnostics together. No measured data are used.

## 约定与限制

沿用各向同性膜系的材料格式和入射顺序，入射介质无损，默认折射率 1。
真空波长、厚度、采样间距都用 nm。采用 exp(−iωt)，从 −z 侧入射到
+z 侧基底。仅适用横向均匀、无磁、被动膜系与单波长相干光。入射角
和偏振由场决定，无需且不能另传。首界面入射切向电场 ex、ey 以峰值
V/m 输入，每点为 [实部,虚部]。行沿 +y，列沿 +x，首点位于原点。周期
网格每轴 1–64 点，采用可分离离散傅里叶变换，奈奎斯特级次取负号。

逐频率将切向电场投影到横向波矢方向 p 及 s = ẑ × p，法向入射取
p 为 +x。分别应用膜系复振幅。按上式重建纵向电场，反射时纵向相对
切向符号翻转。反变换保留相干干涉。reflected 为首界面纯反射场，
transmitted 为末界面透射场，可含倏逝波。两者均按实验室坐标返回
ex、ey、ez。

不同频率在一个周期内积分时正交，按上述导纳计算法向功率。
input_power_w 为一个周期内入射功率。T 包含进入吸收性基底的功率，
A 仅为有限膜层吸收之和。layer_A 是逐层吸收占比，不提供空间热源
分布。能量闭合残差仅作数值检查。

不支持零输入、倏逝或掠入射照明及各层精确截止。为避免舍入噪声
触发奇异值，忽略横向场模平方占比不超过 10⁻²⁶ 的频率。请检查忽略
占比、奈奎斯特功率占比、最大入射角和角度数量。近掠入射时忽略的
横向场占比无法约束 p 偏振功率误差。分别扩大窗口和加密采样，检查
周期复制和混叠。请随结果保留输入与诊断。本例无实测数据。
