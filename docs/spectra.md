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

## Rectangular instrument response / 矩形仪器响应

Run `python examples/instrument_band.py` after installation. Apply
rectangular_band from os_photonics.spectra to observations before
calibration. Set coordinate to nm for vacuum wavelength or cm^-1 for
vacuum wavenumber. Give the full width and midpoint bin count in that
coordinate, plus optional angle_width_deg and angle_bins. A zero width
uses one bin. Each observation retains its original id, uncertainty,
nominal samples and band source. Bins describe a single incoherent
instrument average. They do not increase the observation count.
The spectral and angular weights assume independent uniform responses.
Check convergence in both axes. For measured joint response functions
supply their quadrature samples directly to calibrate.

An air-backed n=2 film of thickness 15000 nm at normal incidence has
T = 1/(1 + 9 sin²(4πd/λ)/16). Uniform averaging over one fringe
(166⅔ cm⁻¹) centered at 600 nm gives T = 0.8 exactly. At the center
alone it transmits 1. Fitting the mean with a monochromatic model
selects the wrong candidate, 15034.842 nm. With 64 bins and the
illustrative σ = 10⁻⁵ the correct candidate fits to roundoff. The
other differs by about 8.84 σ. This is a two-candidate test only.

安装后运行上述脚本。拟合前按真空波长 nm 或真空波数 cm⁻¹ 提供
仪器全宽及中点积分格数，可再指定角度全宽和格数。每个观测仍只有
一个误差和编号。假设光谱与角度独立且均匀，需逐轴检查加密结果。
有实测联合响应时可将积分样本直接交给 calibrate。合成 15000 nm
膜层在一个完整波数条纹上的平均透射率为 0.8，中心却为 1。忽略仪器
带宽会误选 15034.842 nm。此结论限于文中两个候选。
