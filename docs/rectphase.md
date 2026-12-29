# Open-guide polarization phase / 开放波导偏振相位

```js
const rectphase=require('./os_photonics/rectphase.cjs');
const input={wavelength_nm:1550,n_core:3.48,n_clad:1.44,core_nm:[500,220],
  length_nm:2000,incident_sqrt_W:[[1,0],[0,1]]};
const r=rectphase(input);
console.log(r.status,r.phase_difference_rad,r.differential_delay_fs,r.plus_W,r.minus_W);
```

### English

Use [rectbound](rectbound.md) dimensions and real constant indices.
Both reflection sectors propagate through a uniform straight section.
length_nm is the distance between planes, incident_sqrt_W gives the two
incoming power waves [Ex sector, Ey sector] as [real,imaginary] pairs.
Use the returned rectbound magnetic coefficient sign convention at both
planes. Distinct reflection parities make the integrated cross-power
vanish. These channels are hybrid modes. The sum and difference outputs
refer to an ideal unitary modal analyzer with rows (1,±1)/√2.
They do not predict transmission through a free-space polarizer.

With exp(−iωt), propagate each coefficient by exp(+i β L). Phase and
delay differences use Ex minus Ey and are unwrapped. beat_length_nm
is λ/|Δn|, suppressed when Δn vanishes or its magnitude is no larger
than the observed order or scale change. The output amplitudes are
reported only if both center-frequency trials give binding witnesses.

For a relative angular frequency step frequency_step (default 0.002,
range 0.00001–0.02) hold the Hermite scale fixed in nm and differentiate
β at two centered step sizes. Compare transverse magnetic coefficients
in this orthonormal basis using absolute normalized inner products.
tracked requires valid witnesses, positive slopes and overlaps ≥0.99
at all perturbations. An untracked slope suppresses differential_delay_fs.
Tracking is a continuity diagnostic. It cannot exclude unresolved
crossings within a symmetry sector.

The independent energy delay uses cU/P, where U is integrated peak-phasor
energy (ε|E|²+μ|H|²)/4 per length and P = 1 W. This equality to group
index assumes lossless nondispersive media and an exact eigenfield.
The finite variational trial space itself changes with propagation
constant through its divergence constraint. A small projected residual
or equality of electric and magnetic energy does not guarantee a correct
derivative. Compare slope_minus_energy with step_delta. basis and scale
subtract the lower-degree or wider-scale trial from the fine result.

The synthetic example yields Δphase 5.19499 rad, 0.11421 W and 1.88579 W
in the analyzer. Differential delays are 5.95841 fs from the slope and
5.77724 fs from field energy. Widening the basis functions changes the
energy delay by 3.51 fs. These are truncation-sensitive estimates.
Run node tests/rectphase.cjs and node tests/rectbound.cjs for the square
degeneracy, polarization exchange, independent wavelength derivative,
spatial energy integral and power checks.

### 中文

采用 rectbound 的矩形尺寸和无色散实折射率，均匀直波导长度为 length_nm。
incident_sqrt_W 按 Ex、Ey 镜面对称扇区给出两个复功率波，单位 √W。
两端使用相同磁场系数符号约定。两扇区由奇偶性保证积分交叉功率为零。
采用 exp(−iωt)，正向传播因子为 exp(+i β L)，相位与时延均按 Ex 减 Ey。
plus_W、minus_W 对应理想等权模态和差分析器，不能直接当作自由空间偏振片读数。

仅两扇区中心频率均有导模证据时给出传播场。折射率差未超出加阶或尺度变化时
不报告拍长。用固定物理尺度的 Hermite 基按两个步长做中心频差，
要求频率扰动后的横向磁场系数归一重叠至少为 0.99，且仍有导模证据和正斜率。
未通过时抑制差分群延迟。跟踪不能排除扇区内的未分辨交叉。

独立对照采用时均电磁能量积分与功率之比。有限基的无散约束依赖传播常数，
即使电磁储能相等，导数也可能有误差。示例相差 5.19499 rad，分析器两路
0.11421 和 1.88579 W。频率斜率与场能得到差分延迟 5.95841 和 5.77724 fs，
改变基函数尺度则场能差分延迟变化 3.51 fs。结果仍明显依赖截断。
