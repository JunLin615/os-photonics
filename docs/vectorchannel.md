# Full-vector dielectric channel / 全矢量介质通道

```js
const vectorchannel=require('./os_photonics/vectorchannel.cjs');
const input={wavelength_nm:1000,spacing_nm:250,
  index_grid:Array.from({length:5},(_,j)=>Array.from({length:7},(_,i)=>
    j===2 && Math.abs(i-3)<2 ? 2 : 1.45))};
const r=vectorchannel(input);
console.log(r.modes.map(m=>[m.n_eff,m.power_W,m.curl_residual,
  m.mesh_delta_n_eff,m.window_delta_n_eff]));
```

This synthetic one-cell-thick strip gives n_eff ≈ 1.69023 at 1 W.
Doubling transverse resolution changes the index by −0.04531 while
adding one outer cell per side changes it by −0.000643. The small
Maxwell residual does not establish mesh convergence. Run
`node tests/vectorchannel.cjs` for analytic rectangular-guide dispersion,
a layered slab recurrence, hybrid fields, flux, charge conservation and
rejection of below-cutoff or unconverged candidates.

合成单格厚芯层示例在 1 W 归一下有效折射率约 1.69023，网格加密变化
−0.04531，四边各加一格变化 −0.000643。麦克斯韦残差虽小，网格仍需细化。
测试含均匀矩形波导解析色散、平板递推、混合模式、功率、散度及拒绝情形。

## Scope and grid / 适用范围与网格

A straight z-invariant rectangular box with perfect electric conductor
(PEC) walls, real positive isotropic lossless indices, μᵣ = 1 and
exp(iβz−iωt). Unlike the [scalar channel](channel.md), this uses all
six Maxwell components and does not require weak guidance. A propagating
box mode can be wall-confined. It need not be a bound open dielectric
mode. No leakage rate or open-boundary accuracy is inferred.

Use index_grid[y][x] at cell centers with 3–12 cells per axis. The origin
is the center of the box. Corner (i,j) is at ((i−Nx/2)h,(j−Ny/2)h)
for pitch h = spacing_nm. Both pitch and vacuum wavelength_nm use nm.
With rows along +y and columns along +x, peak phasors [real,imaginary]
in V/m and A/m are sampled as follows.

| fields | position from corner (i,j) | rows × columns |
| --- | --- | --- |
| Ex, Hy | (+h/2,0) | (Ny+1) × Nx |
| Ey, Hx | (0,+h/2) | Ny × (Nx+1) |
| Ez | (0,0) | (Ny+1) × (Nx+1) |
| Hz | (+h/2,+h/2) | Ny × Nx |

The strongest transverse electric sample is real positive. The signed
axial flux is h² Σ Re(Ex Hy* − Ey Hx*)/2 with h in metres, summing each
product on its own grid. Normalize to 1 W over the cross section.

沿 z 均匀、理想电导体矩形盒壁、各向同性无损非磁介质。全六分量求解不依赖
弱导近似。盒内传播模可能由壁面限制，不能直接视为开放介质导模或推断泄漏。
每轴 3–12 个单元，折射率给在单元中心，坐标原点取盒中心。真空波长与间距
均用 nm。行沿 +y，列沿 +x。上表给出从对应单元角点起算的分量位置。最强横向
电场样点取正实值。复峰值相量按交错网格分别积分纵向坡印廷通量，归一为 1 W。

## Discrete problem / 离散问题

Let e denote free transverse E edges, excluding tangential wall values.
C is oriented circulation per cell and D the outgoing edge difference
at interior vertices, without division by h. Let εₜ and ε_z average n²
from the two edge-adjacent and four vertex-adjacent cells respectively.
With b = βh and k = 2π/λ₀, eliminating Ez from Gauss's law gives

    b² e = (kh)² εₜ e − Cᵀ C e − Dᵀ ε_z⁻¹ D εₜ e
    Ez = i ε_z⁻¹ D εₜ e / b.

Recover H from curl E = i k Z₀ H. Check the opposite curl equation
and both divergences. divergence_E is the norm of D εₜ e + i b ε_z Ez
divided by ‖εₜ e‖. divergence_H uses the corresponding cell-centered
difference relative to transverse H. The first divergence is enforced
by construction. The independent curl_residual uses all free E samples
and scales by kh ‖εₜ e‖, using Z₀H in the curl. Reject residuals above
10 tolerance_n2, nonpositive power and duplicate or unphysical candidates.

去掉壁面切向电场自由度。C 表示单元环量，D 为内部节点出边差分，两者均不除
间距。边和节点分别用相邻二格和四格的相对介电常数平均。用高斯定律消去 Ez，
再由电场旋度恢复 H。电位移散度由构造保证，另检验磁场散度和反向旋度。
散度均按相应横向场范数归一，反向旋度按上式比例归一。拒绝残差超限、功率
非正、重复或非物理解。

## Numerical checks / 数值核验

Banded LU and real inverse iteration target leading orders of the shifted,
generally nonsymmetric matrix. Successive vectors are orthogonalized, then
the triangular coupling is undone before testing the original eigenproblem.
Request count 1–4. Default tolerance_n2 is 10⁻⁸ in squared-index residual,
max_iterations 300 (1–1000). An unresolved order stops higher extraction.
Slow convergence or failure is possible for clusters, large contrast and
ill-conditioned pivots. The iteration cannot certify spectral completeness.

mesh splits each cell into four at fixed walls. window extends each outer
index by padding_cells per side (default one, at most 24 total cells per
axis). Deltas compare equal order only. Check mode identity near crossings.
edge_transverse_fraction counts ε-weighted transverse electric samples
on the first free ring. It is not a radiated-power fraction.

带状消元与实逆迭代针对一般非对称算子。正交化后还原上三角耦合再检查原方程。
count 支持 1–4 阶，默认平方折射率残差容差 10⁻⁸、迭代上限 300。未解析时
停止提取更高阶。近简并、大反差和病态主元可能导致慢收敛或失败，不保证全谱。
mesh 固定壁面将每格四分；window 沿边延拓折射率，默认每边补一格，扩后每轴
最多 24 格。差值按序号比较，交叉附近需另核对模式。边缘指标为最外自由环
横向电场的介电加权模方比例，不能解释为辐射功率。
