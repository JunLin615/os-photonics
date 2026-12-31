"""Synthetic local LC reflection and outgoing angular spectrum. Both packages installed."""
import json
import numpy as np
import os_optics_lc as lc
from os_photonics import lc_exchange, solve

stack = dict(wavelength_nm=532, incident_n=1.5, substrate_n=[1.4, 5.],
             layers=[dict(n=dict(source="synthetic", samples=[[500, 1.5, 0], [550, 1.6, .01]]),
                          thickness_nm=90), dict(n=2., thickness_nm=35)])
mirror, check = lc_exchange.mirror(**stack)
assert check["absolute_difference"] < 1e-12
print(check)

material = lc.Material(n_o=lc.Cauchy(1.48, .004), n_e=lc.Cauchy(1.60, .012),
                       k11_pn=14., k33_pn=16., eps_par=3.5, eps_perp=7.5)
cell = lc.Cell(material, gap_um=3., mode="VA", pretilt_deg=88., alignment_azimuth_deg=30.,
               incident_index=1., mirror=mirror)
drive = lc.DriveMap.linear(4, 0., 6.)
pattern = [[0, 3, 2], [3, 0, 2]]
field = np.array([[[1, .5j], [1, 0], [1j, -1]], [[1, 0], [0, 1], [-.2, .3]]])
native = lc.pattern_field(cell, drive, pattern, field, 532., method="berreman")
record = json.loads(json.dumps(lc_exchange.pack(native.table, source="synthetic LC")))
args = dict(pattern=pattern, incident_xy=field, dx_nm=5000., dy_nm=6000.)
request = lc_exchange.outgoing(record, **args, z_nm=50000.)
physical = np.stack([np.asarray(request[key]) @ np.array([1., 1j]) for key in ("ex", "ey")], axis=-1)
assert np.max(np.abs(physical+native.field)) < 1e-12
assert abs(np.sum(abs(physical)**2)/np.sum(abs(field)**2)-native.power_ratio) < 1e-12
out = solve(request)["result"]
for i, key in enumerate(("ex", "ey")):
    # A periodic plane's mean is its zero order.
    expected = physical[..., i].mean()*np.exp(2j*np.pi*request["n"]*request["z_nm"]/532)
    assert abs((np.asarray(out[key]) @ np.array([1., 1j])).mean()-expected) < 1e-12
print(native.power_ratio, np.max(np.abs(physical+native.field)))
try:
    lc_exchange.outgoing(record, **dict(args, pattern=[[1]], incident_xy=[1, 0]))
except ValueError:
    pass
else:
    raise AssertionError("missing drive level")
