# Stratified FDFD port modes / 分层介质频域差分端口模式

```js
const fdfdmode = require('./os_photonics/fdfdmode.cjs');
const input={wavelength_nm:1550,polarization:'TM',spacing_nm:10,count:2,padding_cells:50,
  index_profile:[...Array(100).fill(1.45),...Array(22).fill(3.48),...Array(100).fill(1)]};
const r=fdfdmode(input);
console.log(r.modes.map(m=>[m.n_eff,m.window_delta_n_eff,m.mesh_delta_n_eff,m.power_W_m]));
```

Synthetic TM example, no measured material data. Expect n_eff ≈ 1.900008,
window shift +0.0000273, mesh shift −0.001554 and forward power 1 W/m.
Run `node tests/fdfdmode.cjs` for analytic, conservation and symmetry checks.

合成 TM 示例不使用实测材料数据。有效折射率约 1.900008，扩窗变化
+0.0000273，加密变化 −0.001554，正向功率 1 W/m。

## Coordinates and constitutive law / 坐标与材料

Lossless, isotropic, nonmagnetic, invariant in y and z. Supply real positive
indices in 3–4096 equal-width cells from −x to +x. Put interfaces on cell
faces. The grid midpoint is x = 0. The first and last cells must represent
the respective exterior claddings. Supply vacuum wavelength and cell width
h = spacing_nm in nm. For exp(iβz − iωt), let ε = n², k = 2π/λ₀.

- TE uses F = Ey and q = 1. TM uses F = Hy and q = 1/ε.
- Both obey (qF′)′ + q(k²ε − β²)F = 0. F and qF′ are continuous.
  At face j+½ the discrete flux is 2 qⱼ qⱼ₊₁ (Fⱼ₊₁ − Fⱼ) /
  [(qⱼ + qⱼ₊₁) h]. This is the two half-cell series resistance rule.
  At the box walls F vanishes a half step outside the extreme centers.
- Multiplying F by √q gives a symmetric tridiagonal problem for
  (kh)²(max ε − n_eff²). Sturm counts, bisection and reorthogonalized
  inverse iteration resolve the highest indices without a weak-guidance
  expansion.

无损、各向同性、非磁介质沿 y 和 z 均匀。沿 +x 依次给出 3–4096 个等宽单元
的正实折射率，界面位于单元面，窗口中心为 x = 0。首尾单元代表两侧外包层。
真空波长和单元宽度均用 nm。相位约定 exp(iβz − iωt)。TE 主场 Ey，系数
q = 1；TM 主场 Hy，系数 q = 1/ε。界面主场与加权导数连续，面系数取调和平均。
两端外移半格给主场零值。用 √q 缩放后对称三对角化，通过斯图姆计数、二分
和再正交逆迭代求解，无需弱导展开。

## Power and port exchange / 功率与端口交换

Peak phasors are [real, imaginary]. At x_nm cell centers the fields
E_V_m and H_A_m are Ey,Hx for TE and Ex,Hy for TM. The largest absolute
primary sample is chosen positive. At the N−1 interior face_x_nm locations
Hz_A_m = −iF′/(k Z₀) for TE or Ez_V_m = iF′/(k Z₀⁻¹ ε) for TM,
using the same numerical flux. Z₀ = 376.730313668 Ω.
Integrate −Re(Ey Hx*)/2 or +Re(Ex Hy*)/2 with h in metres to obtain
1 W/m along +z. Preserve these positions, signs and normalization when
projecting a two-dimensional solve. beta_rad_m assumes continuous z.
A discretized z derivative requires its own dispersion and flux conversion.

峰值相量用 [实部,虚部] 表示，主场绝对值最大点取正。x_nm 单元中心上
E_V_m、H_A_m 对应 TE 的 Ey、Hx 或 TM 的 Ex、Hy。纵向场按相同离散通量
在 N−1 个内部面 face_x_nm 上计算。按米制步长积分以上坡印廷通量，沿 +z
归一为 1 W/m。二维求解器投影须保留采样位置、符号及功率约定。beta_rad_m
按连续 z 计算，若 z 也离散，须另行处理数值色散及通量换算。

## Convergence / 收敛

Request count from 1 through min(32,N). box_count counts discrete eigenvalues
above both cladding light lines before residual screening. Only bound candidates
with residual_n2 ≤ tolerance_n2 and margin_n2 > tolerance_n2 (default 1e−8)
are returned. Residuals use squared-index units. A missing order cannot rule
out weak confinement. Clustered eigenvectors can rotate.

window adds padding_cells of cladding on each side at fixed h (default
ceil(N/4), range 1–2048). mesh splits every cell in two at fixed physical walls.
Deltas compare the same order against the original and are null when absent.
These are sensitivity checks. Neither difference bounds the error of the
unbounded problem or the material model.

count 为 1 至 min(32,N)。box_count 为残差筛选前超过两侧包层光线的有限窗
离散本征值个数。仅保留折射率平方残差不超过容差且包层裕量大于容差的候选，
默认容差 1e−8。未返回某阶不能排除弱束缚，近简并时基底可旋转。window 固定
间距并向两端各补 padding_cells 个包层单元，默认向上取整 N/4。mesh 固定
物理窗口，将每格等分为二。差值为同阶相对原始结果的变化，缺失时返回空值。
两者仅用于敏感性检查，不能保证无限域误差或材料准确性。

With 2 μm of cladding per side in the example, [aslab](aslab.md)
predicts 2.835205 (TE) and 1.897965 (TM). Halving h from 10 to 5 nm
reduces absolute index errors from 0.001105 to 0.000277 and from
0.002070 to 0.000517 respectively. Tests also compare both longitudinal
interface fields and reconstruct local flux balance in every interior cell.

两侧各 2 μm 包层时，独立解析解为 TE 2.835205、TM 1.897965。间距从
10 nm 减至 5 nm，两者绝对误差均约降至四分之一。测试还逐个对照两界面
的纵向场，并由输出场重建各内部单元的通量平衡。
