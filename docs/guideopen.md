# Open transverse guide benchmark / 横向开放波导对照

```js
const guideopen=require('./os_photonics/guideopen.cjs');
const input={wavelength_nm:1000,spacing_nm:100,dz_nm:50,n_core:2,n_clad:1,
  defect_indices:[2.3,2.3],padding_cells:[3,6,10,18]};
const r=guideopen(input);
console.log([r.status,r.R,r.T,r.radiation,r.balance_error,
  r.boxes.map(b=>b.radiation)]);
```

Synthetic TE guide on the same finite-difference lattice as
[guidebox](guidebox.md), infinite in both x and z. The open result is
R ≈ 0.022199, T ≈ 0.964815 and radiation ≈ 0.012986. With respectively
3, 6, 10 and 18 cladding cells on **each** side, reflecting boxes instead
send 0, 0.029383, 0.004548 and 0.009544 into nonguided propagating
channels despite unitary scattering. Width errors oscillate. The phase
differences matter for [guidegdd](guidegdd.md) derivatives as well.

合成 TE 算例沿 x 和 z 无限延伸，采用与 guidebox 相同的差分格点。开放解的
反射、透射和辐射占比分别约 0.022199、0.964815 和 0.012986。两侧各填
3、6、10、18 格包层时，反射盒中非导传播通道占比分别为 0、0.029383、
0.004548、0.009544。尽管矩阵为酉，扩窗误差仍然振荡。相位误差也会影响
群延迟与色散。

## Geometry and reference / 几何与参考

One central x cell has real n_core above the real uniform n_clad. Over
1–32 consecutive z rows, defect_indices replaces that cell's index.
Only that column may change. Input is the single bound mode from −z,
exp(−iωt), normalized to unit incident power per y width. r and t refer
to the first and last changed cell centers, z = 0 and (L−1)d.
R and T are guided powers. radiation_left and radiation_right group
the outgoing continuum by axial direction. No material absorption.
Input lengths wavelength_nm, spacing_nm h and dz_nm d are in nm.
Require k h n_clad < 2 and k d max n < 2, with k = 2π/λ.
Finite boxes add one unchanged lead row at either end and remove the
two added propagation steps from both complex amplitudes. padding_cells
takes distinct integers 1–19, or [] to skip comparisons.

中心芯区沿 x 仅占一个网格，折射率高于均匀包层。沿 z 方向连续 1–32 个
芯格以 defect_indices 替换，其他位置不变。负时间指数，唯一束缚模从负 z 端
单位功率入射，参考面在首末改变单元中心。R、T 为导模功率，连续谱辐射按
纵向传播方向分组。无材料吸收。真空波长、横向和纵向步长均用 nm。盒解
在两端各加一行未扰动引线，再从复振幅中扣除两步传播相位。每侧包层数取
1–19 的互异整数，空数组可跳过盒解。

## Open lattice Green function / 开放格林函数

Let a=(d/h)², K=(kd n_clad)² and V=(kd)²(n_core²−n_clad²).
The transverse operator is a times the second difference plus K
and a rank-one central perturbation V. Its central resolvent for
spectral parameter s above the band follows by matching a decaying
geometric sequence on both sides,

    1 / [sqrt((s−K)(s−K+4a)) − V].

The pole gives λg = K + sqrt(4a²+V²) − 2a and central spectral weight
w = V/sqrt(4a²+V²). The jump across the band gives continuum density

    λ(t) = K − 4a sin²(t/2),    0 < t < π,
    ρ(t) = (2a sin t)² / [π (V² + (2a sin t)²)].

The identity w + ∫ρ dt = 1 checks the continuum sampling. For axial
separation m choose γ+1/γ = 2−λ with outward current or exponential
decay. The axial kernel is γ^|m|/(γ−1/γ). Combine the weighted pole
and **both** continuum parts to obtain the core-to-core matrix G.
With Δⱼ = (kd)²(nⱼ²−n_core²), solve (I + G diag Δ)u = u_inc
for primary field relative to unit incident center amplitude.

横向算子由均匀差分加中心单点扰动组成。匹配两侧衰减等比序列可得上面的中心
预解式，极点留数给出束缚权重，割线跳变给出连续谱密度。权重和应为 1。
各分量沿 z 取向外传能或指数衰减根。叠加离散极点及传播、倏逝两部分连续谱
得到芯格间格林矩阵，自洽求解缺陷位置相对入射中心振幅的场。

For every propagating continuum channel, sum the complex source waves
−Δⱼ uⱼ with their outgoing phases before squaring. Multiply by
w/(2 sin θg) and integrate against ρ(t)/(2 sin θ(t)), with γ=exp(iθ).
This computes radiated power independently of 1−R−T. Simpson quadrature
uses a squared coordinate on each side of λ=0 to remove the grazing
singularity. panels per side defaults to 512 (16–4096, divisible by four).
The solver compares half resolution, spectral weight, equation residual
and energy balance against tolerance (default 10⁻⁷). Unresolved values
remain diagnostic only and their box comparisons are suppressed.

传播连续谱内先相干叠加各格源项，再按离散通量权重求积，独立于 1−R−T。
在掠射阈值两侧用平方变量消去奇点。每侧默认 512 段，另比较半分辨率。
频谱权重、方程残差、功率平衡和加密变化若不满足容差，结果只作诊断。

## Evidence and limits / 证据与限制

Run `node tests/guideopen.cjs`. A single defect is independently checked
by Fourier integration along z and matching the outgoing transverse chain
after subtracting the guided pole. Additional checks cover reciprocity,
uniform propagation and doubled integration panels. With n_core = 1.02
and only 16 panels the spectral weight error is about 0.034 despite
energy closure near roundoff. A two-cell padding misses the guided mode.
This is an open **discrete** reference. Refining h changes physical core
width. Do not infer continuum convergence for a fixed-width slab,
TM behavior, arbitrary defects or leakage rates.

单缺陷用独立纵向傅里叶积分复核，先扣除导模极点，再匹配横向出射链。
另检查互易、均匀传播和积分加密。芯折射率 1.02、每侧 16 段时，即使能量
近乎闭合，权重误差仍约 0.034，补两格的有限盒也未找到束缚候选。此为开放
离散参考，改变 h 会改变芯层物理厚度，不能推断固定厚度连续极限、TM、
任意缺陷或漏模衰减率。
