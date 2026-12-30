# Axial response table / 轴向响应表

```sh
python -m os_photonics --python-example jones_table | python -m os_photonics.jones_table
```

The installed example is a synthetic diagonal matrix check, independent
of the shell solver. With NumPy, it gives axial extrema of ±4e−21 N
before numerical padding. Without NumPy expect missing_dependency.
The Python entry is `os_photonics.jones_table.solve(**request)`.

For a computed case call `jones_table.export` with forms from
[axial_forms](jones_axial_flux.md), radius_nm, wavelength_nm,
irradiance_W_m2, squared_norm, source, operator_error and budget_source.
Retain the full generating input and commit. Each complex matrix entry
uses [real, imaginary]. Use a single wavelength and geometry, +z and
−z waves with lab xy components at the sphere center, vacuum exp(−iωt).
Irradiance is per unit squared norm. The table applies only to the
specified total squared norm and leaves lateral observables unspecified.

Provide a nonnegative spectral norm error per matrix (N, Nm, W, W)
per unit squared norm. For vᴴ M v its contribution is at most the
squared norm times that error. Specify forward_fraction=[low, high],
a nonnegative absolute numerical tolerance per quantity and a separate
fraction_tolerance. For a fixed fraction use [p,p]. The solver checks
the absolute dual gap and power fraction errors. A failed check leaves
the interval null. Otherwise the bounds add both operator and numerical
padding. Inspect signed gaps and the source of each budget. Floating
checks cannot certify rounding or establish a material error bound.
An extremal input for one observable need not realize the others.

Run `python -I tests/jones_table.py` and
`python benchmarks/jones_table.py` for the
[registered test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234791256).
The second script requires SciPy too. Its budgets are computed from
the order-15 reference itself and test only propagation of the
difference from order 13.

安装示例用合成对角矩阵检验接口。响应表只限所列真空波长、球心
参考、几何和总平方范数，按正向 xy 和反向 xy 排列复分量。
矩阵元为实虚数对。每量输入单位平方范数下的谱范数误差、数值
绝对容差和共同的分束比容差。对偶间隙或分束误差超限时该量范围
为空。其余加上模型与数值预算，仍依赖调用者提供的误差依据。
算例直接用两截断阶的矩阵差作预算，只验证该差的传播。
