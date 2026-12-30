# Two spectral channels / 双通道光谱重心

```sh
python -m os_photonics --python-example spectral_centroid | python -m os_photonics.spectral_centroid
python -I tests/spectral_centroid.py
python -I benchmarks/centroid_counts.py
```

Use os_photonics.spectral_centroid.infer with fixed red and blue on
counts, then dark counts in the same order. dark_duration_ratio is
off time divided by on time. Declare a known support centered at
center_nm with positive half_nm in vacuum nm. The response is calibrated
in counts per input energy. For x=(λ−center_nm)/half_nm the red
fraction must be (1+x)/2 within absolute split_error and blue its
complement. Before splitting allow a common multiplicative efficiency
1±efficiency_error varying arbitrarily over the band. red_gain bounds
the relative red channel scale. Keep all calibration evidence separate.
This requires stationary power, unsaturated linear Poisson channels
and stable backgrounds. Stray light outside the support invalidates it.

For each of four Poisson means invert two Chernoff tails with total
budget alpha. Subtract the dark intervals after time scaling. If
either net interval lies entirely below zero, return incompatible.
Let [r,R] and [b,B] be net intervals and [g,h] the gain range.
With efficiencies in [u,v] the red power fraction lies in

    [ru/(ru+Bhv), Rv/(Rv+bgu)].

Use 0 or 1 for indeterminate endpoints. Subtract/add split_error,
map fractions to normalized coordinates, then scale to wavelength.
Use half_bound_nm to compare with a
[force centroid budget](radial_tail.md#known-power-centroid--已知功率谱重心).
offset_nm avoids subtraction of nearly equal wavelengths. The
Poisson inversion is numerical binary64, without directed rounding.
Coverage is conditional on calibration and stated assumptions.

[Fixed synthetic draws](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231302954)
use NumPy. Each entry below counts trials meeting ±0.0002 nm out of
48, with 16 per spectrum. Reusing the same draws with either exact
calibration or 0.1% efficiency and gain allowances and 0.0001 split
error gives identical decisions. Both analyses cover every injected
mean. They share 432 draws, so 864 checks do not imply 864 independent
observations.

| support half width (nm) | 10⁴ | 10⁶ | 10⁹ nominal signal counts |
|---|---:|---:|---:|
| 0.001 | 48 | 48 | 48 |
| 0.01 | 0 | 32 | 32 |
| 0.05 | 0 | 0 | 32 |

计数按红、蓝顺序输入，扣除按时长折算的暗计数。宽度 0.05 nm 的
留出内点双线在最高计数时通过 16/16。这里按功率标定；若量子效率
恒定，等功率的 λ₀±h 双线按光子数加权会偏红 h²/λ₀，在 532 nm、
h=0.05 nm 时约 4.70e−6 nm。计数本身不提供带外阻断、增益、同步
或实际光谱响应的保证。
