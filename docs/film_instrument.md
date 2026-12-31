# Polarimetric current calibration / 谱角联合检偏标定

With NumPy, run `python -BI tests/film_instrument.py` after installation.
The synthetic script makes mixed exposures, fits a receiver, round-trips
its JSON and predicts current through a film. Use one receiver and one
arm per calibration. For example, with the script's grid and rows

```python
from os_photonics.film_instrument import calibrate, propagate, read
model = calibrate(observations=rows, **grid)
rays = [dict(wavelength_nm=631, angle_deg=30, sp_sqrt_W=[[.01,0],[0,.01]])]
stack = dict(substrate_n=1.5, layers=[dict(n=2, thickness_nm=81)])
at_receiver = propagate(stack, rays, port=model["port"])
print(read(model, at_receiver))
```

Supply increasing wavelengths_nm and angles_deg, source identifying the bench
and reference data, port reflection or transmission. Each observation has
a unique id, kind synthetic or measured, current_A, positive sigma_A, rays
at the receiver and split fit (standards only), standard, material or product
(the last three withheld). Reserve separate physical specimens and runs.
Independent measurement status counts caller-declared observations within
the grid. It cannot establish independence or validate a source. Keep raw
data elsewhere when it cannot be shared.

Angles always refer to front incidence in degrees. The optional isotropic
[filmports](filmports.md) adapter takes front illumination in the same format
as the receiver rays. Each pair gives real and imaginary parts of tangential
s then p in √W, strip width integrated, exp(−iωt), referenced to the respective
outer interface. Axes stay fixed on reflection. Combine mutually coherent
fields at a common reference before listing independent rays.

Fit one shared dark current (empty rays give a dark reading) plus the sum of
z†Hz over rays. H is Hermitian in A/W. Entries are Hss, Hpp, Re Hsp, Im Hsp at
each wavelength then angle. Bilinear interpolation is convex, so positive
semidefinite nodes suffice. Near zero eigenvalues are flagged boundary within
64 machine epsilons times the node's largest component. Negative fits outside
that allowance and rank loss disable readout. No clipping or extrapolation.
The fit does not recover absolute Jones phase or separate gain and throughput.

Weighted SVD uses independent known Gaussian current errors and exact inputs.
The covariance is root times root transpose in flattened node order with
dark last. Shared noise in the fit propagates once to a total reading.
Residuals are predicted minus observed. z_observation divides by observation
sigma alone. Calibration sigma excludes model discrepancy, interpolation
error and specimen uncertainty. Missing indices are zero based. Nonempty
gaps suppress the whole requested reading. This discrete model provides
no continuous performance bound.

安装 NumPy 后运行上述合成测试。按反射或透射支路分别标定，以前侧入射角和
真空波长索引。外界面固定切向 s、p 功率振幅按实虚对输入，模方单位 W。
各光线互不相干，同一路内保留复相位。空光束测暗流。只有 fit 标准曝光
进入拟合。standard、material、product 分别留出标准、材料和成品，需调用方
确保物理独立性。缺实测标 missing，不能把合成残差当作实测证据。
各节点拟合厄米响应矩阵，双线性插值，暗流共用。秩亏、非物理或越界不出
整机读数。标定标准差按全协方差传播，仅含独立电流噪声，未含材料、插值及
模型误差。不能分离响应度与透过率，不能恢复绝对相位或给出连续区间保证。

## Manufacturing variants / 工艺变体与成品对照

```python
from os_photonics.film_instrument import compare
variants = {"nominal": stack, "as_built": dict(stack, layers=[dict(n=2, thickness_nm=83)])}
records = [dict(id="sample-A", rays=rays,
                product=dict(kind="synthetic", source="trial", current_A=5e-5, sigma_A=1e-7))]
report = compare(model, variants, records, reference="nominal")
```

Supply **incident** rays here. Each exposure may include a new, independent
product reading for the same arm and beam. product_z combines its standard
uncertainty and calibration sigma in quadrature. Compare alternatives against
that same reading. The residuals share errors. Avoid treating them as independent
or using a fit-selected product for blind validation. delta_A subtracts the
reference design. delta_sigma_A uses the difference of calibration weights
before applying the covariance root. Any out-of-grid ray skips that exposure.

输入为入射光束，可附同支路同光束的独立成品读数。差值按方案减参考，
先减共同标定权重再传递协方差，抵消共用暗流。成品标准化残差仅合并独立
读数与标定标准差。各方案共用成品读数，残差相关。若据此选型须另做盲验。
