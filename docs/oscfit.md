# Passive dispersion from index samples / 被动色散拟合

Run `os-photonics example oscfit` for the synthetic input. Supply a source, material_id, kind (synthetic or measured), fixed positive epsilon_inf and 1–8 line centers (resonance_nm) with positive gamma_over_omega0. Each distinct vacuum wavelength_nm has real n, nonnegative extinction k, independent positive sigma_n and sigma_k, and split fit or holdout. Keep validation inside the fit interval. At most 512 rows.

For exp(−iωt), each susceptibility is f/(1−x²−iγx), x = resonance_nm/wavelength_nm. Fit f ≥ 0 by enumerating active sets with reorthogonalized QR. Whiten complex permittivity errors through the inverse local derivative 1/[2(n+ik)] and the two index uncertainties. linearized_chi2 is approximate for small errors. A relative pivot ≤ 1e−9 flags an unresolved basis. The pivot is order dependent and does not certify parameter uniqueness.

Evaluate exact index residuals separately on both splits. Only when both largest absolute normalized components stay within max_fit_z and max_holdout_z can material be passed as layer n to film. Zero strengths give a constant index. The supplied rounded synthetic rows recover 0.71999953 and 0.04000021. No extrapolation, correlated uncertainty model or validation against real data.

固定共振位置、阻尼及背景介电常数，以非负强度保证被动性。拟合和留出数据使用不同波长，分别核对折射率和消光系数的标准化偏差。留出值不参与拟合，超过限值或基底退化时不发布材料。样例来自合成数据，不能据此推断真实材料或拟合唯一性。
