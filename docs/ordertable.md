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

## Conical vector orders / 锥形入射矢量级次

```python
import json
from os_photonics import solve
device = dict(period_nm=900, angle_deg=25, azimuth_deg=55, thickness_nm=140,
              fill=.5, ridge_n=[1.5, .03], groove_n=1)
case = dict(task="ordertable", solver="conical", source="synthetic", device=device,
            harmonics=[3, 4], wavelengths_nm=[590, 610, 650], amplitude_atol=.01)
with open("vector.json", "w") as stream:
    json.dump(solve(case)["result"], stream)
```

```sh
echo '{"wavelength_nm":602,"angle_deg":25,"azimuth_deg":55,"jones":[[1,0],[0,0]],"axis":[0,0,1],"half_angle_deg":90}' | python -I examples/read_vector_orders.py vector.json
```

Use [conical](conical.md) geometry without slices. Schema
os-photonics/vector-orders/1 records propagating order fields as 3×2
Cartesian power-wave matrices at the two coating planes. The incident
columns are p,s. Fixed output axes avoid sign flips near normal orders.
The independent reader computes the direction using conserved ky and
kx+mλ/P, projects interpolated fields onto the transverse plane, and
applies a 3D cone about a unit vector. Its field is Cartesian xyz.
projection_deficit is part of interpolation_deficit. Hermitian layer
loss matrices act on the original input, retaining polarization interference.

对所有传播级、两面和两列的复场误差使用合并 Frobenius 范数。
逐层耗散直接由节点矩阵插值，不受该场误差阈值保证。示例中 610–650 nm
含约 626.185 nm 的截止，拒绝插值。590–610 nm 的 3 阶与 4 阶对照及
三个额外波长只提供采样证据。独立读取器需要固定入射角和方位角。
