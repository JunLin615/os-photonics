# Beam weighting and heat / 光束加权与点热源

```python
from os_photonics import solve
case = dict(task="beam", source="synthetic",
            stack=dict(substrate_n=1, layers=[dict(n=[1,2], thickness_nm=1e6)]),
            rays=[dict(band="pump", wavelength_nm=532, polarization="s",
                       angle_deg=0, point_m=[x,0,0], power_W=p)
                  for x,p in [(0,0.5),(0.001,1.5)]])
heat = solve(case)["result"]["heat"]
```

Each ray is an incoherent quadrature sample with integrated incident watts and a supplied surface hit in the right-handed bench frame (metres). The opaque limit gives R=1/2, T=0 and reproduces [this exchange fixture](../examples/heat.json). The centroid is 0.75 mm along x. The output carries the input source label. Keep the full request for provenance. Report target projection distances and uncovered watts separately. The model collapses all layer depths and ignores lateral walkoff, substrate heating, scattering, luminescence and thermal conversion delays. Only use the heat export if all film losses thermalize locally. Tiny negative computed absorption down to −1e−12 is rounded to zero in heat only.

Replace stack with spectrum containing kind (synthetic, measured or fitted), source and rows of wavelength_nm, angle_deg, polarization, R, T. Exact matches only. Missing conditions contribute uncovered_W and bound the possible transmitted fraction between zero and full transmission for that portion. Phase and absorption stay unknown. Bounds exclude instrument and quadrature errors.

每个采样点给定入射瓦数与右手 bench 坐标系下的膜面位置（米）。波段按 band 分组，互不相干。膜层吸收全部就地转热时，才能将 heat 交给热学模型。模型忽略层深、横向偏移和基底发热。接收方需另报映射距离和遗漏功率。合成算例用厚吸收层的解析极限核对总功率、各点功率与质心。外部功率谱只做条件完全匹配，缺失部分用透射上下界表示，不推断相位或吸收。
