# Rectangular dielectric modes / 矩形介质芯矢量模

```js
const rectvector=require('./os_photonics/rectvector.cjs');
const input={wavelength_nm:1000,spacing_nm:250,n_core:2,n_clad:1.45,
  core_cells:[3,1],padding_cells:[2,2]};
const r=rectvector(input);
console.log(r.sectors.map(s=>[s.polarization,s.fine.n_eff,s.basis_delta_n_eff,
  s.window_delta_n_eff,s.edge_match?.edge_minus_fine]));
```

## English

The synthetic example returns Ex and Ey sector indices 1.641028 and 1.574679.
The [edge solver](vectorchannel.md) on this one-cell-thick core gives 1.596899
and 1.690228, reversing the ordering. Match by field reflection symmetry.
Doubling the harmonic cutoff changes the estimates by +0.032558 and +0.012249.
Expanding the box by one cell on every side changes them by −0.003139 and
−0.005956 at the same fine harmonic count. These are sensitivity estimates.
The larger box also lowers the physical spatial-frequency cutoff. Neither
solution supplies an open-guide accuracy bound.

Use a lossless nonmagnetic centered rectangle with n_core ≥ n_clad > 0.
core_cells and per-side padding_cells are positive integer [x,y] pairs.
Each total box dimension is at most 12 cells. Multiply by spacing_nm to get
physical dimensions. The Ritz integrals use the exact rectangular interface.
The edge solver uses one sample per cell. wavelength_nm is in vacuum.
harmonics (default 6, range 3–8) bounds each Fourier index in base, doubled
in fine and wide. Keep only the leading branch in each of two symmetry
sectors. Ex denotes even-even Ex with odd-odd Ey, and conversely for Ey.
Among the first two edge modes require projected transverse E intensity
fraction above 0.999999. Mixtures and missing matches give null.
above_cladding only compares indices. All walls are PEC.

For exp(iβz−iωt), expand the magnetic phasor in H_series_A_m, summing
each row as (A sin x cos y, B cos x sin y, i C cos x cos y).
Here x,y in the trigonometric factors denote mπX/W, nπY/H with position
X,Y from the lower left. Multiply each nonconstant 1D factor by √2.
Rows sharing m,n must be added. The largest normalized basis coefficient
is real positive. Reconstruct E = i Z₀ curl H / (k₀ n²) inside each material.
Peak fields give 1 W by integrating Re(E × H*)·z/2.

With a=mπ/(Wk₀), d=nπ/(Hk₀), b=β/k₀, impose aA+dB=bC
exactly. Form the weak curl n⁻² curl operator on this orthonormal space
using analytic sine and cosine products. Bisect b between 0 and n_core
using positive definiteness of the matrix divided by k₀² minus identity.
This assumes a single lowest-branch crossing in the sector. A failed low-end
propagation test or a near-zero root reports cutoff. Inverse iteration gives
the magnetic coefficients. residual measures the projected eigenproblem.
Interface jumps can converge slowly, especially for strong contrast.
No radiation, absorption, higher-branch tracking or degeneracy separation
is inferred. Run node tests/rectvector.cjs for the analytic PEC limit,
first dielectric perturbation derivative and direct spatial flux integrations.

## 中文

输入为居中的无损非磁矩形芯和 PEC 盒。芯层及每侧包层格数分别用
core_cells、padding_cells 表示，均按 [x,y] 给正整数，每轴总格数最多 12。
间距和真空波长用 nm，芯折射率不小于包层。harmonics 取 3 至 8，默认 6，
细解和加宽盒将谐波上限翻倍。每个镜面对称扇区只求最低分支。
Ex 表示 Ex 双偶、Ey 双奇，Ey 扇区相反。前两个交错网格模的横向电场
投影占比须超过 0.999999 才匹配，混合或缺失时返回 null。

磁场采用上式无散三角基，矩形界面用解析积分，按平移方向传播常数二分检查
旋度弱形式的正定性，假定各扇区最低分支单次过零。H_series_A_m 以左下角为原点，
非零阶一维因子乘 √2，同阶项求和。时间因子 exp(−iωt)，峰值场功率 1 W。
residual 只反映投影方程精度。above_cladding 仅表示高于包层折射率。

合成例中两扇区细解为 1.641028、1.574679，单格厚芯层的交错网格结果却为
1.596899、1.690228，排序相反。提高谐波上限改变 +0.032558、+0.012249，
四边各加一格改变 −0.003139、−0.005956。固定谐波数加宽盒也会降低空间频率上限。
这些变化不能作为开放边界误差上界。测试包括均匀盒解析色散、一阶介电微扰和独立空间功率积分。
