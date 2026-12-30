# Partial coherence · 部分相干

For multiple thin screens choose method [screens](screens.md). 多面薄屏可用 screens 方法。

Run `node tests/coherence.cjs` in a checkout. This synthetic two-point
source has equal intensities, complex degree of coherence −0.5i and
visibility 0.5. 在仓库根目录运行上述测试。本例为合成双点源，两点强度
相同，复相干度为 −0.5i，条纹可见度为 0.5。

```js
const coherence = require('./os_photonics/coherence.cjs');
const result = coherence({
  method:'waves', wavelength_nm:600, dx_nm:200, dy_nm:200, z_nm:0,
  modes:[
    {weight:0.75, field:[[[1,0],[0,1]]]},
    {weight:0.25, field:[[[1,0],[0,-1]]]}
  ],
  pairs:[[0,1],[1,0],[0,0]]
});
console.log(result.intensity, result.pairs);
```

## Input

Compute second-order statistics at **one vacuum wavelength**. Use either
[periodic propagation](waves.md) with method waves or [vector focusing](focus.md)
with method focus. Keep geometry, propagation medium, wavelength and
sampling at the top level. Both methods assume exp(−iωt) and +z propagation.
Each mode contains only a finite nonnegative weight and a coherent input:
field for scalar waves or ex and ey for transverse vector samples.
Use the selected solver's grid and units, identical across modes. Focus
requires vector samples. No automatic weight normalization occurs.

Add complex fields **within** a mode to model coherent interference.
Separate modes are mutually incoherent. Any finite positive semidefinite
input covariance can be supplied via a factorization W = B B†. Reshape
each column of B into a mode with weight 1 using the same spatial and
component ordering used to form W. Alternatively use eigenvectors as
fields and their nonnegative eigenvalues as weights. No diagonalization
or estimation from measurements occurs here. Keep the original model,
sampling, units and any discarded eigenvalues with the result.

## Results and limits

intensity is the sum of weighted squared field magnitudes, including
longitudinal E for vector models. Flatten waves in row-major order
(shape [height,width]) and focus in points_nm order (shape [count]).
Optional pairs select zero-based output indices a,b, including a=b for
a local polarization matrix. For fields E after propagation the result is

    csd[i][j] = Σ weight E_i(a) conj(E_j(b))
    trace = Σ_i csd[i][i]
    mu = trace / sqrt(intensity[a] intensity[b]).

Use [real,imaginary] pairs. Component order is x,y,z or one scalar.
For E(a)+exp(iα)E(b) with identical bases and no extra attenuation,
the squared amplitude average is S + 2 Re(exp(−iα) trace) where S is the
sum of both intensities. Its extrema are S ± 2|trace| and visibility
is 2|trace|/S. A zero denominator yields null. Roundoff can cause tiny
negative minima. The trace assumes polarization-insensitive detection
of electric intensity. For vector fields, inspect the full matrix for
correlations that cancel in the trace.

Electric intensity uses squared input units, not normal power flux.
Focus also returns weighted time-averaged poynting_w_m2 and pupil_power_w.
diagnostics retains solver checks in mode order. Refine both the mode
ensemble and the spatial grids. Time scales with the number of modes.
This model does not infer delays, bandwidth or temporal correlations.
Examples use synthetic data only.

## 输入与输出

在单一真空波长下计算二阶统计量。method 取 waves（周期角谱传播）或
focus（矢量聚焦），均采用 exp(−iωt)，沿 +z 传播。几何、介质和波长在
顶层统一指定。每个模式仅含非负有限权重 weight 及相干场。标量输入用
field，矢量用 ex 和 ey。聚焦只接受矢量。网格和单位沿用所选求解器，
各模式必须一致。权重不会自动归一化。

相干场请在同一模式内先按复振幅相加，不同模式之间互不相干。任意
有限维半正定输入互谱矩阵可分解为 W = B B†，把 B 各列按原空间和
分量次序还原为模式，权重取 1。也可用特征向量和对应的非负特征值。
本模块不执行分解或实测反演。应保留来源、单位、采样及截断特征值。

intensity 为加权场模平方之和，矢量含纵向电场。waves 按行展开，
focus 按 points_nm 顺序展开。pairs 给出从零开始的输出点对 a,b。
上式 csd 的第一点不取共轭，第二点取共轭。各元素均为 [实部,虚部]。
分量顺序为 x,y,z 或单个标量。同一点对给出局域偏振矩阵。mu 为迹
归一化的复相干度。等基底两路电场直接叠加并扫描第二路相位时，返回
强度极值及可见度。分母为零时相应结果为空。偏振相关性可能在迹中
抵消，须查看完整矩阵。舍入误差可导致微小负极小值。

强度单位为输入电场单位的平方。聚焦另返回加权时间平均能流密度
和入瞳功率。diagnostics 按模式保留诊断。应分别加密模式集合及空间
采样。计算量随模式数量线性增长。未模拟带宽、时延和时间相关性。
示例无实测数据。
