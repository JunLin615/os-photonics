# Periodic grid comparisons / 周期结构网格对照

From the checkout with Node 18+, run `node tests/convergence.cjs`.
在仓库根目录使用 Node 18+ 运行上述测试。下例仅使用合成材料。
The example uses synthetic indices.

```js
const convergence = require('./os_photonics/convergence.cjs')
const input = {
  device:{wavelength_nm:532,period_nm:800,thickness_nm:180,
    fill:0.5,ridge_n:1.8,groove_n:1,substrate_n:1.5},
  harmonics:[3,4,5], slices:[20,40,80],
  power_atol:0.01, amplitude_atol:0.01
}
const result = convergence(input)
console.log(result.TE.status, result.TM.reasons)
console.table(result.TE.grids)
console.table(result.TM.fourier_changes[1].orders)
```

## Procedure / 使用方法

Use a binary grating or a shifted stack as described for [TE](grating.md) and
[TM](tm.md). Supply vacuum wavelengths and lengths in nm. The front is
the incident side, propagation is toward +z, and incidence rotates
toward +x in degrees. Omit fields and grid settings inside device.
Set two or three increasing harmonics levels (M = 0…16) and slices
levels (N = 1…1024). The solver runs both polarizations. Each Fourier
comparison fixes the largest N. Each axial comparison fixes the largest
M. The finest grid is shared, giving five solves per polarization for
three levels on both axes. Keep the input with results for reproduction.

使用 [TE](grating.md) 与 [TM](tm.md) 说明中的二元光栅或错位多层光栅。真空波长和
长度单位为 nm。光从前表面入射，沿 +z 传播，朝 +x 偏转角度为正。device
内部省略 fields 和网格设置。在顶层分别设置两级或三级递增的 harmonics
（M = 0…16）和 slices（N = 1…1024）。两种偏振分别计算。比较傅里叶阶数
时固定最大 N，比较轴向切片时固定最大 M。两轴共用最细网格，各三级时
每种偏振求解五次。复算需要保留输入。

Match by signed order m and exterior side, including only waves that
propagate on that side in both grids. Compare tangential electric
amplitudes, Ey for TE and Ex for TM, relative to incident tangential
electric amplitude. Reflection refers to the front face and transmission
to the back face, for exp(−iωt). Complex amplitude_delta is finer minus
coarser [real,imag]. amplitude_change is its magnitude. No phase
unwrapping is needed. power_delta and power_change are the signed and
absolute differences of incident-normalized order powers.

按有符号级次 m 和出射侧匹配，仅比较两套网格在该侧都能传播的波。
比较相对入射切向电场的复振幅，TE 取 Ey，TM 取 Ex。反射参考前表面，
透射参考后表面，时间约定 exp(−iωt)。amplitude_delta 为细网格减粗网格
的 [实部,虚部]，amplitude_change 为复差的模，无需相位展开。
power_delta 与 power_change 分别为入射功率归一化的各级功率差和绝对差。

## Interpretation / 结果解释

Both thresholds are absolute and caller supplied. power_atol covers
changes in each propagating order and total R,T,A, balance residuals
and negative total power checks. amplitude_atol covers complex
amplitude changes. Both comparisons on each axis must pass. The
example gives these maximum changes, with powers including totals.

两项阈值均由调用者给定，为绝对容差。power_atol 用于传播级和总 R、T、A
变化量，以及功率残差和总功率负值检查。amplitude_atol 用于复振幅变化。
每个方向的两次对照均需通过。下表为样例最大变化量，功率包括总量。

| Axis / 加密 | TE power | TE amplitude | TM power | TM amplitude |
| --- | ---: | ---: | ---: | ---: |
| M 3 → 4 | 0.002580 | 0.005331 | 0.001856 | 0.003542 |
| M 4 → 5 | 0.002389 | 0.007786 | 0.001429 | 0.002223 |
| N 20 → 40 | 0.000717 | 0.001606 | 0.001634 | 0.001736 |
| N 40 → 80 | 0.000179 | 0.000400 | 0.000405 | 0.000432 |

The label sampled_changes_within_limits describes only the tested grids.
For example, the TE Fourier amplitude change increases here. Differences
cannot bound the remaining error or guarantee a monotonic trend. Check
further refinements, especially at resonances. These comparisons do not
validate near fields, evanescent amplitudes or material data.

sampled_changes_within_limits 仅描述已测网格。例如上表中 TE 的傅里叶
加密振幅变化反而增加。网格差无法保证剩余误差上界或单调趋势。共振附近
尤其需要继续加密。本检查未验证近场、倏逝波幅或材料数据。

Status is unresolved when a threshold fails or any of these apply.
Only two levels give one comparison. An exterior order may be at cutoff
within floating-point resolution. The coarsest M may omit a propagating
order, or the finest M may lack an extra evanescent order. The coarsest
axial grid may have two or fewer samples per shortest bulk wavelength
based on real indices. These are limited screens. Solver errors such as
a singular block propagate to the caller. For incomplete spectra the
listed matched differences exclude missing orders.

超出容差或出现以下任一情况时标记 unresolved。某轴只有两级，只有一次
对照。外部级次在浮点分辨率内达到截止。最粗 M 遗漏传播级，或最细 M
没有额外倏逝级。最粗轴向网格按折射率实部计算的最短体波波长采样数
不超过二。这些检查只能筛查部分风险。奇异矩阵等求解错误直接返回调用者。
频谱不全时，匹配差值不包含缺失级次。

## Layer checks / 逐层检查

For stacks, each N must accommodate all layers. Inspect layer_slices
and layer_absorption in grids. Absolute differences in layer_changes
enter max_power_change, so opposing errors cannot cancel in total A.
The zero-based unrefined_layers lists layers whose counts fail to
increase on any step (layer_not_refined). The undersampled_layers list
checks every axial grid against the bulk wavelength in each layer.
Both flags make the result unresolved, even if powers barely move.

多层时每个 N 至少要等于层数。在 grids 中核对实际切片数与逐层吸收。
逐层吸收变化绝对值参与最大功率变化判据，防止各层误差互相抵消。
层号从零开始。任何一次加密后局部片数未增加的层记入 unrefined_layers，
任一网格在该层未达到体材料波长采样要求的层记入 undersampled_layers。
任一情况均标记为未解决。
