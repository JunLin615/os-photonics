# Batch thickness maps / 批次厚度图

```sh
python -m os_photonics.deposition examples/constants.csv examples/thickness.csv < examples/batch.json | python -m os_photonics
```

```python
import json
from pathlib import Path
from os_photonics import solve
from os_photonics.deposition import import_batch

spec = json.loads(Path("examples/batch.json").read_text())
request = import_batch(spec, "examples/constants.csv", "examples/thickness.csv")
print(solve(request)["result"]["scenarios"][0])
```

Use one source kind and batch per request. See [nominal recipe](../examples/batch.json), [optical constants](../examples/constants.csv) and [site measurements](../examples/thickness.csv). Supply the exact headers. Use UTF-8 and decimal points. Store raw files together with their digests and retain temperature, technique and uncertainty evidence. Treat all outputs as private if the input is restricted.

The constants file uses material_id, vacuum wavelength in nm and passive n+ik. The importer sorts wavelengths, rejects duplicate material wavelengths and relies on film interpolation within range. Site coordinates are in mm in the coating plane. Each site needs one absolute thickness in nm per layer, numbered from zero at incidence, matching material ids, identical position and positive weight across layers. Define the origin, orientation and meaning of weights in source. No missing layers are imputed. Output points follow first occurrence order. The adapter computes deviations relative to the nominal thickness and supplies them to [tolerance](tolerance.md).

The synthetic 600 nm example reduces to two half-wave layers at the center and a quarter-wave high-index layer at the edge. Exact R values are 0 and 0.36. A 3:1 weighting gives R=0.09 yet only 75% of sampled weight passes both optical and process limits. These fractions do not estimate manufacturing yield. Index uncertainty and correlations between sites are not propagated.

每批分别提供材料常数、膜厚图及名义设计。真空波长和绝对厚度使用 nm，面内坐标使用 mm，入射侧第一层编号为 0。每个测点必须有完整膜层记录，同一测点的坐标与权重一致。原始数据可保留在本地。合成测试中，中心与边缘反射率分别为 0 和 0.36。加权平均 0.09 低于限值 0.10，但边缘膜厚及反射率均不合格。加权合格比例不代表实际良率。

## From sites to a pupil / 从测点到瞳面

Run `python examples/site_aperture.py` after installation. Use
reflected_pupil from os_photonics.site_pupil or pass the same keyword
arguments as JSON to `python -m os_photonics.site_pupil`. Supply the
unmodified import_batch output as batch, with explicit surface patch
area_mm2 and external opd_m per site. A null OPD leaves phase unknown.
Optional amplitude defaults to one. Manufacturing weights do not
determine aperture areas. The example's 1 W yields 0.18 W reflected
for equal areas and 0.09 W for center to edge areas of 3 to 1.

Use x in the incidence plane, y along s and +z into the stack.
Relative to surface_center_mm, x′ = −x cos θ and y′ = y since x′
follows s × reflected ray. Areas scale by cos θ once. The resulting
[coatedpupil](coatedpupil.md) request assumes disjoint flat patches
without interpolation. Inspect process limits separately. Two sites
are insufficient to characterize a continuous image.

安装后运行上述示例。逐点提供实际代表的表面面积（mm²）和外部光程差
（m），光程差为空时保留缺测。制造统计权重不直接当作光学面积。1 W
入射下，两点等面积时反射 0.18 W，中心与边缘面积比 3 比 1 时为 0.09 W。
表面 x 在入射面内，y 沿 s，+z 进入膜层。相对指定中心，展开瞳面横轴
沿 s 与反射方向的叉积，x′ = −x cos θ，面积只投影一次。假设各点代表
互不重叠的区域，不作测点间插值。须单独核对工艺限制，两点不足以验证
连续成像性能。
