# Import local spectra / 导入本地光谱

```sh
python -m os_photonics.spectra examples/vendor.csv --wavelength-unit um --power-unit percent --source synthetic --kind synthetic --specimen witness --instrument ideal
```

```python
from os_photonics import solve
from os_photonics.spectra import read_spectrum
table = read_spectrum("examples/vendor.csv", wavelength_unit="um", power_unit="percent",
                      source="synthetic", kind="synthetic", specimen="witness", instrument="ideal")
ray = dict(band="pump", wavelength_nm=532, angle_deg=45, polarization="unpolarized", power_W=1)
print(solve(dict(task="beam", source="synthetic", spectrum=table, rays=[ray]))["result"])
```

Use one specimen and instrument configuration per UTF-8 file. Required headers are wavelength, angle_deg and polarization (s, p or unpolarized). Include at least one R or T per row. Optional sigma_R, sigma_T are absolute standard uncertainties in the same units. In percent mode 0.2 means 0.002 of incident power. Choose nm or um and percent or fraction. Set kind to measured only for actual measurements. A row retains its ending line number and the table records a SHA-256 digest. Keep the raw file privately. The importer rejects duplicate conditions and inconsistent passive powers. Review calibration and uncertainty before resolving such conflicts.

Beam only matches exact conditions. Explicitly unpolarized rows cannot predict s or p rays. A missing value remains null. Each band reports known wattage sums and incident watts without a channel (unknown_R_W or unknown_T_W). uncovered_W counts absent rows. Power bounds assume passivity, using at most one minus the known fraction for the missing channel. These bounds omit measurement uncertainty. No phases, absorption or heat are inferred.

每个文件只用一种样品和仪器配置。按入射功率比例或百分数明确填报单位，波长使用真空 nm 或 µm。例中透射率 3%，标准不确定度为 0.2 个百分点。未偏振记录只匹配未偏振入射，不能拆成 s 和 p。缺失反射时，按无源性只可得 0 至 97% 的范围，不能推断吸收、相位或热源。上下界未包含测量不确定度。原始文件留在本地，注意脱敏来源与样品标识。
