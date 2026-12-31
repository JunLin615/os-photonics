"""Synthetic pulse spectra and peak phasors against independent overlaps."""
from io import BytesIO
import numpy as np
from os_photonics.yee3d import project, record, solve, MU, C
from os_photonics.yee_modes import receive, transfer


def pairs(z):
    return np.stack((z.real, z.imag), axis=-1).tolist()



def uniform(x, y, direction="forward"):
    z = np.broadcast_to(np.array([x, y])[:, None, None], (2, 4, 5))
    return dict(plane=0, direction=direction, E=pairs(z))


modes = dict(x=uniform(1, 0), elliptical=uniform(1, 2j), back=uniform(0, 1, "backward"))
ones = np.ones((4, 5))
f, b = (1-1j, 2j), (-.5j, 3+4j)
e = np.array([(a+d)*ones for a,d in zip(f,b)])
h = np.array([(b[1]-f[1])*ones, (f[0]-b[0])*ones])/(MU*C)
geometry = dict(axis="z", index=1, basis=["x","y"])


def synthetic(phasor, scale):
    keys = ("E_V_m", "H_A_m") if phasor else ("E_V_s_m", "H_A_s_m")
    plane = dict(geometry)
    for k, z in zip(keys, [e, h]):
        plane[k] = [pairs(scale*z)]
    maps = dict(request=dict(pitch_nm=125, source="synthetic"), planes=[plane], wavelengths_nm=[550])
    result = receive(maps=maps, index=1., modes=modes, phasor=phasor)
    row = result["lines"][0]
    factor = np.sqrt((.5 if phasor else 2)*ones.size*(125e-9)**2/(MU*C))
    for name, expected in zip(modes, (f[0], (f[0]-2j*f[1])/np.sqrt(5), b[1])):
        z = complex(*row["channels"][name]["amplitude"])
        np.testing.assert_allclose(z, scale*factor*expected, rtol=1e-13)
    for side, target in (("forward", sum(abs(x)**2 for x in f)), ("backward", abs(b[1])**2)):
        g = row["planes"][0][side]
        np.testing.assert_allclose(g["captured"], target*abs(scale*factor)**2, rtol=1e-13)
        np.testing.assert_allclose(g["captured"]+g["remainder"], g["total"], rtol=1e-13)
    return result


for phasor, scale in ((True, 1), (False, 1e-15j)):
    r = synthetic(phasor, scale)
    t = transfer(signal=r, reference=r, incident="x")["lines"][0]
    np.testing.assert_allclose(complex(*t["channels"]["back"]["amplitude"]), b[1]/f[0])
    assert transfer(signal=r, reference=r, incident="x", floor=1.)["lines"][0]["unresolved"]=="weak"
    print(r["unit"], t["channels"]["back"])

case = dict(source="synthetic", shape=[4,5,6], steps=12, pitch_nm=50, courant=.5,
            drives=[dict(axis="x",ijk=[2,2,2],J_A_m2=[1e12]+[0]*11)], probes=[], cells=[])
planes = [dict(axis="z",index=3)]
waves = [155., 600.]
stream = BytesIO()
record(case, planes=planes, output=stream)
stream.seek(0)
maps = project(stream, wavelengths_nm=waves)
gate = solve(**case, plane_readout=dict(planes=planes,wavelengths_nm=waves))["plane_spectrum"]["gates"][0]
modes["duplicate"] = modes["x"]
modes["spot"] = dict(plane=0, direction="backward", E=pairs(np.array([ones, np.eye(4,5)])))
actual = receive(maps=maps, index=1., modes=modes)
assert actual["lines"] == receive(maps=gate, index=1., modes=modes)["lines"]
for row in actual["lines"]:
    assert row["channels"]["x"]["coefficient"] is None
    print(row["wavelength_nm"], row["channels"]["x"]["amplitude"])

del modes["spot"], modes["duplicate"]
# Real carrier on the half-step grid, one complete cycle. Verify the T/2
# transform and absolute phase before normalizing independent input and output.
import json
n = 16
dt = 550e-9/(n*C)
archive = BytesIO()
header = dict(schema="yee-planes-1",request=dict(steps=n,shape=[4,5,6],pitch_nm=125,
              source="synthetic real harmonic"),planes=[dict(axis="z",index=1)],dt_s=dt)
np.save(archive, np.array(json.dumps(header)))
for step in range(n):
    phase = np.exp(-2j*np.pi*(step+.5)/n)
    np.save(archive, (phase*np.concatenate((e,h))).real)
archive.seek(0)
pulse = receive(maps=project(archive,wavelengths_nm=[550]), index=1., modes=modes)
cw = synthetic(True, 1.)
for name in modes:
    a, b0 = (complex(*v["lines"][0]["channels"][name]["amplitude"]) for v in (pulse,cw))
    np.testing.assert_allclose(a, b0*n*dt, rtol=1e-13)
    ratios = [transfer(signal=v, reference=v, incident="x")["lines"][0]["channels"][name]
              for v in (pulse,cw)]
    np.testing.assert_allclose(ratios[0]["amplitude"],ratios[1]["amplitude"],rtol=1e-13,atol=1e-14)
