# Collection cone / 收集锥

```python
from os_photonics import solve
request = solve({"task":"examples"})["collect"]
for na in (0.50, 0.70, 1.50):
    result = solve(dict(request, na=na))["result"]
    print(na, result["outgoing_W"], result["collected_W"])
```

Provide a grating, tm or lattice device, incident power_W, side (transmission or reflection), numerical aperture na and unit axis in fixed lab coordinates. The normal is +z into the structure. The axis must point into the selected half-space. The cone half-angle is asin(na/n) in that medium. Each propagating order carries normal flux. Output directions are unit vectors and margin_rad is the angular distance inside the cone (negative outside). Exact boundary orders are included within 1e−14 rad. The model refuses inadequate Fourier coverage of propagating orders. Independently refine retained harmonics and slices.

The default synthetic TE example sends about 1.881 W of 2 W into the substrate. With an on-axis NA of 0.50 only the zero order passes, about 0.864 W. The first orders enter at NA = 532/800 and the second at twice that value. These are angular selection estimates for an infinite periodic device. Finite illuminated area, overlapping order profiles, pupil aberrations, vignetting, polarization-dependent collectors and detector efficiency require additional modeling.

指定波长、结构、接收侧、实验室坐标下的单位轴、数值孔径和入射瓦数。沿 +z 进入结构，反射侧收集轴指向负 z。输出各传播级次的方向、瓦数和距收集锥边界的角裕量。合成例中基底总透射约 1.881 W，但正轴 NA 0.50 只收集约 0.864 W。模型只做理想角度筛选，不含有限光斑、像差、渐晕及探测器效率，数值精度需另做加密检查。
