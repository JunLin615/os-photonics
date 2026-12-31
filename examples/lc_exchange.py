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

# Outside normal incidence the LC native table stores tangential electric
# amplitudes relative to the specular carrier. Retain that carrier exactly.
inc = lc.Incident(jones=(1,.5j),polar_deg=31.,azimuth_deg=-17.)
oblique = lc.pattern_field(cell,drive,pattern,inc,532.,method="berreman")
saved = json.loads(json.dumps(lc_exchange.pack(oblique.table,source="synthetic oblique LC")))
pitches = dict(dx_nm=5000.,dy_nm=6000.,z_nm=50000.)
job = lc_exchange.outgoing(saved,pattern=pattern,incident_xy=inc.jones,**pitches)
actual = np.stack([np.asarray(job[key]) @ [1.,1j] for key in ("ex","ey")],axis=-1)
np.testing.assert_allclose(actual,-oblique.field,atol=1e-12,rtol=0)

# Check one uniform pixel per level against native plane-wave flux, then
# compare phase and the longitudinal field after 50 um of propagation.
theta,phi = np.radians([inc.polar_deg,inc.azimuth_deg])
uv = np.sin(theta)*np.array([np.cos(phi),np.sin(phi)])
w = np.cos(theta)
flux = w*(sum(abs(z)**2 for z in inc.jones)+abs(uv @ inc.jones/w)**2)
for level,ratio,mat in zip(oblique.table.levels,oblique.table.power_ratio,oblique.table.jones):
    job = lc_exchange.outgoing(saved,pattern=[[int(level)]],incident_xy=inc.jones,**pitches)
    out = solve(dict(job,vector_flux=dict(field_unit_v_m=1)))["result"]
    expected = -mat @ inc.jones
    expected = np.append(expected,-uv @ expected/w)*np.exp(2j*np.pi*w*job["z_nm"]/532)
    field = [complex(*out[key][0][0]) for key in ("ex","ey","ez")]
    np.testing.assert_allclose(field,expected,atol=1e-12,rtol=0)
    computed_ratio = out["diagnostics"]["normalized_forward_flux"]/flux
    assert abs(computed_ratio-ratio)<1e-12
    print(level,computed_ratio,ratio)
