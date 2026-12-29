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
