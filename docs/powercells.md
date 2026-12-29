# Passive film power cells / 有损膜系整机功率表

```sh
python examples/oxide_rays.py pump.json
echo '{"rays":[{"angle_deg":50,"wavelength_nm":531.75,"polarization":"p","power_W":0.001}]}' | python -I os_photonics/powercells.py pump.json
```

Run the exporter after installation with a fresh filename. Send the table and
[reader](../os_photonics/powercells.py) to the receiving program. Reading
uses only Python 3.9+ standard libraries. The example uses [published
constants](oxide_transfer.md) and hypothetical geometry and tolerances.

Use `os_photonics.powercells.build(source, stack, bands_nm, angles_deg,
scale_range=[.999,1.001])`. Each axis is a list of closed intervals.
Each Cartesian cell includes separate s and p bounds. Angles in degrees
are measured in the incident medium from the front normal. Wavelengths
are in vacuum. Only the front stack with transparent half spaces is
modeled. The table records the model and common process domain, including
optional layer_radius_nm and index_error from [bandbound](bandbound.md).
Use it only when those assumptions apply. Save the producing commit with
the table.

The Taylor solver supplies pointwise extrema over each panel, including
angle and process errors. Store their hull over each cell. The integral
status concerns the solver's separate average tolerance. It cannot
certify cell width. [0,1] remains possible on an unresolved panel.
No phase, return path, detector weighting or inter-ray coherence is inferred.

Call `read(table,rays,weights=None)` with incoherent powers on the front
surface. Each ray specifies s, p or unknown. Unknown means either or an
arbitrary power mixture. At shared edges take the union conservatively.
Missing domains return uncovered input indices and W and allow any passive
power split. Each covered box is intersected with R+T+A=1. To maximize a
linear merit, start at the three lower limits and allocate remaining power
to the largest dimensionless coefficient first, up to its upper limit.
Reverse for the minimum. Use weights such as {"R":-1,"T":1,"A":0} for
signed contrast. Default merit T+A is power missing from reflection.
Separate rays may realize incompatible extremes, so sums are outer bounds.

样例在 531.75 nm、50° p 光、入射 1 mW 时，分别相加透射和吸收上界
约为 284.65 µW，同时利用反射下界可将两者之和限制到约 283.43 µW。
独立特征矩阵抽查三种厚度。另加一条 540 nm 的 1 mW 域外光线时，
保留其全部不确定性。使用者须确认膜料、入射侧、厚度范围、角度和
半无限基底假设。表内没有实测或相位数据。
