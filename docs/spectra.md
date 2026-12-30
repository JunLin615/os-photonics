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

## Measured rectangular transmission windows / 有界误差的矩形透射窗

```sh
python -m os_photonics.spectra examples/passbands.csv \
  --wavelength-unit um --power-unit percent --kind synthetic \
  --source synthetic --specimen plate --instrument boxcar \
  --target-nm 531.99 532.01 | python -m os_photonics
```

With --target-nm the importer emits a complete [bandwindows](bandwindows.md)
request. The Python equivalent is read_windows with the same keyword
arguments as read_spectrum plus target_nm. Use the seven headers from
[passbands.csv](../examples/passbands.csv). Each id must be unique. All
rows must use the same incidence angle, polarization, specimen and
instrument. lower and upper use the declared wavelength unit. The
requested target is always in vacuum nm. T and abs_error_T use the
declared power units. Measurements whose error intervals miss [0,1]
are rejected. A standard deviation column cannot replace an absolute
error bound. Preserve the raw recording with the returned digest and
input_lines. The CSV contains only synthetic values.

带 --target-nm 时读取实际矩形积分窗，不能用仪器标称中心点取代上下边界。
百分比输入下的 0.01 表示 0.01 个百分点，即绝对透射率误差 0.0001。
输出包含原文件摘要、各记录终止行号、输入单位和统一后的波长。
无该选项时保留原有点光谱导入行为。

## Bounded point spectra / 点光谱绝对误差界

```sh
python -m os_photonics.spectra examples/bounded_plate.csv --passive-bounds \
  --kind synthetic --wavelength-unit um --power-unit percent \
  --source synthetic --specimen plate --instrument spec > spectrum.json
```

```python
import json
from os_photonics import solve
with open("spectrum.json") as f:
    table = json.load(f)
rays = [dict(wavelength_nm=532,angle_deg=45,polarization=p,power_W=w,band="pump")
        for p,w in (("s",3),("p",1))]
print(solve(dict(task="beam",spectrum=table,rays=rays,source="synthetic"))["result"])
```

Use `read_spectrum(..., passive_bounds=True)` for the same importer.
Include an abs_error_R or abs_error_T value for each reported coefficient
in the declared power units. Zero asserts exact data. Repeated rows
constrain one fixed response and must hold simultaneously. Keep the same
instrument configuration. Pass the resulting table to [beam](beam.md)
to check the joint constraints. Do not reinterpret a standard deviation
as an absolute bound. This mode retains nonnegative readings whose lower
bounds admit a passive response, even if the central sum exceeds one.

For the exact synthetic row R=T=0.45 unpolarized, the two polarization
remainders sum to 0.2. The 3 W and 1 W rays give 0.2 to 0.6 W
unaccounted. Separate R and T intervals each span 0.9 to 2.7 W.
Combining their minima would incorrectly permit 2.2 W unaccounted.

限定同一试样与仪器条件，重复记录按区间交集使用，保留行号、原始文件摘要
和输入单位。未计入反射和透射的功率可能包括漏收、散射或吸收。无法直接
充当热源。普通点光谱模式仍要求条件唯一。

### Compare beams through the same plate / 共用一片器件的光束比较

Continue the preceding example.

```python
table["comparison"] = dict(numerator="pump",denominator="other",channel="T")
other = [dict(r,band="other",power_W=w) for r,w in zip(rays,(2.5,1.5))]
q = dict(task="beam",spectrum=table,rays=rays+other,source="synthetic")
print(solve(q)["result"]["comparison"])
```

Request the ratio of two **output powers** using channel T or R.
For a trial ratio t minimize or maximize N−tD, summing the signed
linear objectives over the projected response polygons. Evaluate
each polygon at its vertices. Responses at equal wavelength and
signed angle are identical for the two beams, even at unrecorded
conditions where the full square is available. Different settings
may vary independently. Bisect 61 times. Without summary mode the
min and max records include a feasible s,p coefficient pair per
condition. Brackets describe floating-point search resolution.
If the lower denominator is at most 10⁻¹⁰ of its incident watts the
ratio remains unresolved. No interpolation or gain calibration is
implied.

At 532 nm the two output intervals are [0.9,2.7] and [1.35,2.25] W.
Separate extremes suggest [0.4,2]. With the same unknown Tₛ=x and
Tₚ=0.9−x, the ratio (0.9+2x)/(1.35+x) ranges from 2/3 to 1.2.
The installed test also adds the 580 nm row and checks all four
corners against the returned extrema.

同一波长、角度复用相同的 s 和 p 功率系数。返回两束输出瓦数之比。
两个输入总功率不同时，如需比较透射率还要乘以分母束与分子束的
入射功率比。分母可能为零时保留未定状态。

### Shared power calibration / 共用功率标定

Optional `spectrum.common_scale={"source":"synthetic reference","range":[0.8,1.2]}`
multiplies all indicated R,T values **and their absolute errors** by
one positive g. Use only with passive_bounds. This assumes the same
gain for all recorded wavelengths and both channels, without additive
offset. All rows constrain g, including unused wavelengths. The CSV
importer still checks nominal row feasibility. The solver rejects
inconsistent input at the lowest g.

Every feasible assignment at g scales down to a feasible assignment at
h≤g by multiplying even the unmeasured powers by h/g. Thus feasibility
is a prefix of the interval, minimum collected powers occur at its
left endpoint, and every jointly attainable power ratio occurs there
too. The maximum of each linear objective on a fixed-g slice is concave
because the constraints are jointly linear in g and the powers.
Bisect the upper feasibility edge, then use ternary search separately
for maxima of R,T and R+T. For any retained interval [a,b] the value
at a times b/a bounds the maximum. Include the narrow uncertain
feasibility edge. Results use ordinary floating-point arithmetic and
the nominal passive feasibility tolerance, without directed rounding.
Peak locations are candidates. They need not coincide. Reports are
band aggregates only. The maximum scale ratio is 100 and the product
of band count and total rows plus rays is limited to 2048.

For two 1 W s rays use only a T mean of 0.45 at 532 nm and Rₛ=0.6 at
580 nm, with zero local error. Then the maximum transmitted watts at
g is min(0.9g,1)+1−0.6g. Both endpoints miss the peak 4/3 W at g=10/9.
Choosing a different gain per wavelength could falsely permit 1.52 W.

全部波长共用一个正倍率，读数与绝对误差同时缩放。不同功率的最大值
可能出现在不同倍率，不能合成一组实测数据。即使目标光束不使用某个
波长，该行仍可通过无源条件缩小倍率范围。
