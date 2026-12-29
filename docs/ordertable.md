# Portable order amplitudes / 逐级衍射复振幅

From the checkout with the package installed:

```sh
python -c 'from os_photonics import solve; import json; print(json.dumps(solve(solve({"task":"examples"})["ordertable"])["result"]))' > orders.json
echo '{"wavelength_nm":531,"angle_deg":0,"jones":[[1,0],[0,0]],"side":"T","axis_deg":41,"half_angle_deg":2}' | python -I examples/read_orders.py orders.json
```

The second command needs only Python and the JSON file. The table includes
the device recipe. Use synthetic or explicitly redistributable inputs for
shared files. The schema os-photonics/orders/1 stores one fixed incident
angle, one rectangular profile, constant indices and all propagating
orders. Supply ridge_n and groove_n, even for a uniform layer. See
[orderbeam](orderbeam.md) for the geometry and phase references. Amplitudes
are complex [real,imag] in local p,s bases including normal flux factors.
The input Jones vector has unit squared norm. Outgoing fields use the
same power convention. Sum squared norms only for distinct directions.

At each node change the harmonic cutoff and axial slice count independently
using two increasing levels of each. Keep the largest complex coefficient
change over both polarizations and both faces for each refinement. Repeat
at the quarter, half and three-quarter wavelengths and also compare to linear
interpolation. amplitude_atol gates each sampled change separately. These
are diagnostics, not a bound on missed resonances or phase aliasing.
Exact grazing samples are unsupported. Every interval containing an order
cutoff is excluded using the analytic grating equation, including potential
interior crossings. The reader can still use resolved individual endpoints.

axis_deg is measured toward +x from the chosen outgoing normal. Recompute
directions at query wavelength before applying the aperture. Interpolate
node loss separately from the amplitudes. interpolation_deficit is missing
power from complex averaging, never inferred absorption. The synthetic
520–540 nm example has a midpoint discrepancy of 0.000493 but a sampled
discretization change of 0.00266. Neither diagnoses edge diffraction of a
finite device. See [strips](strips.md) for the latter.

独立 Python 读取器只需表格和标准库。各衍射级保存局部 p、s 通量归一
复振幅，按查询波长重算方向后再判定孔径。固定入射角和常数折射率，
遇到级次截止或抽样误差超限就拒绝区间插值。插值造成的功率缺口与
节点推算的物理吸收分开报告。误差来自有限抽样，不能保证区间内无漏峰。
