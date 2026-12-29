# Passive dispersion from index samples / 被动色散拟合

Use `from os_photonics import solve` and `solve({"task":"examples"})["oscfit"]` for the synthetic input. Supply a source, material_id, kind (synthetic or measured), fixed positive epsilon_inf and 1–8 line centers (resonance_nm) with positive gamma_over_omega0. Each distinct vacuum wavelength_nm has real n, nonnegative extinction k, independent positive sigma_n and sigma_k, and split fit or holdout. Keep validation inside the fit interval. At most 512 rows.

For exp(−iωt), each susceptibility is f/(1−x²−iγx), x = resonance_nm/wavelength_nm. Fit f ≥ 0 by enumerating active sets with reorthogonalized QR. Whiten complex permittivity errors through the inverse local derivative 1/[2(n+ik)] and the two index uncertainties. linearized_chi2 is approximate for small errors. A relative pivot ≤ 1e−9 flags an unresolved basis. The pivot is order dependent and does not certify parameter uniqueness.

Evaluate exact index residuals separately on both splits. Only when both largest absolute normalized components stay within max_fit_z and max_holdout_z can material be passed as layer n to film. Zero strengths give a constant index. The supplied rounded synthetic rows recover 0.71999953 and 0.04000021. No extrapolation, correlated uncertainty model or validation against real data.

固定共振位置、阻尼及背景介电常数，以非负强度保证被动性。拟合和留出数据使用不同波长，分别核对折射率和消光系数的标准化偏差。留出值不参与拟合，超过限值或基底退化时不发布材料。样例来自合成数据，不能据此推断真实材料或拟合唯一性。

## From bulk samples to a beam / 从材料到光束

Run `python examples/index_witness.py` after installation. The Python function
`os_photonics.index_csv.read_index(path, source=..., kind=..., material_id=..., instrument=..., wavelength_unit="um")`
takes UTF-8 CSV with columns wavelength,n,k,sigma_n,sigma_k,split and nm or um wavelengths.
It returns input fields for oscfit including raw SHA-256 and line numbers.
Preserve the echoed request with the resulting material to keep these details.

Separate synthetic transmission data from a single-layer characteristic matrix constrain
thickness between 100 and 140 nm. Two independent held transmissions test the result.
A new 1 W beam combines 532 nm s at 47° and 580 nm p at 38°. For each input uncertainty
the script refits both stages at ±0.2σ and ±0.1σ and checks stability of the root sum of
squared sensitivities by source. The combined estimate assumes independent input errors,
one continuous interior optimum and fixed oscillator locations, damping and background.
It excludes model discrepancy, systematic instrument offsets and noise in the new beam.

独立合成见证片用于反演膜厚，材料及透射谱各自有未参与拟合的留出样本。逐项扰动输入后重新反演膜厚，保留材料误差和膜厚补偿的相关性。结果是局部一阶标准不确定度，不是制造公差保证。
