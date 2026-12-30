# Axial flux and spatial substitutions / 轴向通量与空间替换

Install with Node 18+, NumPy and SciPy. From the matching checkout run

```sh
python -m pip install --no-build-isolation .
python -I tests/cylindrical_recoil.py
OPENBLAS_NUM_THREADS=1 python benchmarks/graded_spatial.py > spatial.jsonl
```

[Fixed synthetic comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8224283298).
Each line gives the beam axis, grid diameter, index gradient, reference,
12→16 reference shift and four rows. In keys order the units are N, N m,
W inward and W scattered outside m=+1. Residual means row minus continuum.
The radial Maxwell ODE and polynomial angular integration are independent
of the voxel solve. Circular excitation of a radial body has only m=+1,
so its torque is absorbed watts divided by angular frequency. This identity
cannot be assumed for a lattice.

* sampled uses the radial internal solution at sixth-moment sites with
  independent sphere intersection volumes from nested adaptive quadrature.
  Its increment includes site placement, index sampling and spatial integration.
* engine_fill changes just volumes at those sites. The largest sum of absolute
  volume differences was 0.060 nm³ rounded. This does not test displacement
  of sites or interaction geometry.
* raw and corrected each branch from engine_fill. They replace the field
  with the voxel result, without and with all four polynomial corrections.
  Increments are signed differences including interference. They depend on
  substitution order.

Use os_photonics.cylindrical_recoil.circular_flux with complex counter,
unit direction and transverse vectors, spin ±1 and the voxel moments list.
Use vacuum, exp(−iωt), common laboratory polarization and the forward
irradiance. The reverse amplitude is referenced to the origin. Subtract the
scattered axial first moment from the difference of the two extinguished
powers and divide by c. Subtract ΣmPₘ from spin times total extinction and
divide by ω for torque. mode_W in the benchmark runs from −20 through 20.
Inspect the 12→20 angular shift before interpreting the residual. Net inward
power and local heat_W can differ for substituted fields.

| Cases | Row | Force cap | Torque cap | Net cap | Other cap | Force sign | Joint |
|---|---|---|---|---|---|---|---|
| 12 axial and diagonal | sampled |10|0|0|12|10|0|
| 12 | engine_fill |10|0|0|12|10|0|
| 12 | raw |0|0|0|0|6|0|
| 12 | corrected |6|0|0|12|7|0|
| 6 held [123] | sampled |6|1|1|6|6|0|
| 6 | engine_fill |6|1|1|6|6|0|
| 6 | raw |0|0|0|0|3|0|
| 6 | corrected |4|1|1|6|4|0|

All shifts resolved. Absolute caps are 3e−22, 1e−32, 3e−17 and 1e−17 in
keys order. Joint also requires 5% on nonzero targets and matching signs
(+1 match, −1 opposite, 0 unresolved). None passed jointly. Changing fills
alone moved torque at most 1.14e−35 N m. Even exact field samples missed
the torque cap on 17/18. Improving volume fractions alone looks insufficient.

合成渐变球在真空 532 nm、正向 1000 W/m²、反向中心振幅 +i 下计算。
每行依次列出独立连续参考、固定格点上的内场采样、只替换交叠体积的结果、
未修正及四项修正体素解。后两项增量均相对 engine_fill。角模功率按 −20
至 20 排列。外部通量吸收与体热分别保留，替换场可能不自洽。交叠体积
差对力矩的影响远小于格点采样误差。留出方向六例中修正后仅一例力矩达标，
四例力方向正确，联合判据无一通过。历史体素自旋力矩 0/24、等价旋转和
六七格反号、独立的 488 nm 振幅 2/10 均保留。没有新增实测验证。
