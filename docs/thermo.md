# Surface feedback / 面场回传

Run `python -m os_photonics < examples/thermo.json`. Use the result dictionary of [Physics surface transfer](https://github.com/JunLin615/os-physics/blob/main/docs/transfer.md) as surface, plus its original points_m. The independent fixture is synthetic. Require a shared right-handed bench frame, +z into the optical stack and identical origin, axes and units at both ends. Rotate upstream if needed. The adapter checks projection distances against the supplied maximum and preserves missing samples as null in original order.

Each patch has a single temperature. At reference_K supply real constant layer n and thickness_nm, absolute index derivative dn_dK and fractional expansion_per_K per kelvin. Set coefficients to zero explicitly to hold them fixed. Stay within the supplied material's linear range. External media remain fixed. Local response references the moving front interface. reference_r translates it to the original plane using exp(2 i kz Δz) for the exp(−iωt) convention. The calculation uses full displacement once. Do not add the fitted pose or sag again. At 500 nm a 125 nm translation in air reverses the complex reflection sign.

This parallel-plane model ignores slopes, lateral variation within each footprint, stress optics and strain constraints. It computes one-way optical feedback, with no iterative equilibrium claim.

使用原始查询点和 Physics 的 surface 结果，核对坐标原点、轴向、来源和投影误差。未覆盖点保留为空。示例采用独立合成数据。膜层折射率和厚度按温差作一阶修正，外部介质不变。按完整位移的 z 分量换算参考面反射相位，不再叠加拟合位姿或残余面形。仅适用于局部平行面，未处理倾角、应力光学、受约束膨胀及迭代热平衡。

## Temperature planes / 多温度色散样本

Run `python -m os_photonics < examples/thermal_planes.json`.
Replace a layer's n and dn_dK by thermal_index with source, kind
(synthetic, calculated or measured) and 2–256 planes of temperature_K
and [material](materials.md). Keep thickness_nm at reference_K and
expansion_per_K. Evaluate both surrounding spectra at the requested
vacuum wavelength on their own grids, then interpolate n and k linearly
in absolute temperature. At an exact plane only its spectrum is needed.
No wavelength or temperature extrapolation. The returned layer includes
the bracket and upper-plane weight. Preserve the full input for provenance.
Interpolation is an empirical model with no estimate of between-plane
error or guarantee of causal dispersion. No branch history is inferred.

合成例中，300 K 与 320 K 两条光谱波长节点不同。在 500 nm 分别得到
1.5 和 1.7+0.04i，310 K 插值得 1.6+0.02i。正入射 100 nm 膜层
在 n=1.5 基底上吸收约 0.04536535，安装测试另用单层艾里公式核对
复反射和吸收。未覆盖位置保持空值。模型只适用于给定温度区间内
的局部平衡，不含温度插值误差或相变分支。
