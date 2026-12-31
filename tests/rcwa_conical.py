"""Synthetic conical RCWA controls. Run from an installed package with Node and NumPy."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import rcwa, solve


def unpack(pairs):
    x = np.array(pairs)
    return x[..., 0] + 1j*x[..., 1]


def close(a, b, atol=3e-12):
    np.testing.assert_allclose(a, b, rtol=0, atol=atol)


layers = [dict(thickness_nm=73, shift_nm=45, segments=[[71, 1.2], [183, [2.3, .07]],
                                                        [436, [1.7, .013]]]),
          dict(thickness_nm=98, shift_nm=-101, segments=[[477, [1.9, .03]], [213, 1]])]
base = dict(source="synthetic", wavelength_nm=600, period_nm=690, layers=layers,
            incident_n=1.08, substrate_n=1.3, angle_deg=23, azimuth_deg=41,
            harmonics=[1, 2], tolerance=1e-6)
case = dict(base, polarization="jones",
            samples=[dict(layer=0, local_nm=73), dict(layer=1, local_nm=0)])
trial = rcwa.solve(**case)
cli = subprocess.check_output([sys.executable, "-BI", "-m", "os_photonics.rcwa"],
                              input=json.dumps(case).encode())
assert json.loads(cli) == trial
fine = trial["fine"]
assert trial["status"] == "unresolved"
assert fine["balance_error"] < 1e-12 and max(fine["layer_joule_error"]) < 1e-12
for key in ("E", "Z0H"):
    a, b = (unpack(field[key]) for field in fine["fields"])
    close(a[:, :2], b[:, :2])
close(sum(unpack(fine[key]) for key in "RTA"), np.eye(2))

# Independent axial Pade propagation and 2D Fourier factorization, same retained x.
profiles = [dict(thickness_nm=l["thickness_nm"], shift_x_nm=l["shift_nm"],
                 widths_x_nm=[w for w, n in l["segments"]], indices=[[n for w, n in l["segments"]]])
            for l in layers]
other = {k: base[k] for k in ("wavelength_nm", "period_nm", "angle_deg", "azimuth_deg",
                             "incident_n", "substrate_n")}
crossed = solve(dict(other, task="crossed", period_y_nm=260, layers=profiles,
                     harmonics=2, extra_doublings=2))["result"]
delta = []
for order in fine["orders"]:
    ref = next(o for o in crossed["orders"] if o["side"] == order["side"] and
               o["m"] == order["m"] and not o["n"])
    delta.append(np.max(abs(unpack(ref["jones"])-unpack(order["jones"]))))
loss_gap = np.max(abs(unpack(crossed["layer_loss"])-unpack(fine["layer_absorption"])))
print("crossed: Jones and layer loss gaps", max(delta), loss_gap)
assert max(delta) < 1e-8 and loss_gap < 1e-8

# Independent real-space Gaussian quadrature of every material under circular illumination.
v = np.array([1, 1j])/np.sqrt(2)
nodes, weights = np.polynomial.legendre.leggauss(24)
nodes, weights = (nodes+1)/2, weights/2
samples = [dict(layer=j, local_nm=float(t*l["thickness_nm"])) for j, l in enumerate(layers)
           for t in nodes]
data = rcwa.conical(**base, samples=samples)["fine"]
k0 = 2*np.pi/base["wavelength_nm"]
for j, layer in enumerate(layers):
    x0 = -345 + layer["shift_nm"]
    planes = [a for a in data["fields"] if a["layer"] == j]
    D = np.array([unpack(a["Dx_over_eps0"]) @ v for a in planes])
    E = np.array([unpack(a["E"]) @ v for a in planes])
    for (width, index), A in zip(layer["segments"], unpack(data["segment_absorption"][j])):
        eps = (complex(*index) if isinstance(index, list) else index)**2
        phase = np.exp(1j*k0*np.outer(x0+width*nodes, data["kx_over_k0"]))
        components = [D/eps, E[:, :, 1], E[:, :, 2]]
        square = sum(abs(u @ phase.T)**2 for u in components)
        integral = (weights @ square @ weights)*width/690*layer["thickness_nm"]
        close(k0*eps.imag*integral/data["incident_flux_factor"], v.conj() @ A @ v)
        x0 += width

# Decoupled normal and signed in-plane limits against scalar modal RCWA.
for angle in (0, -23):
    aligned = dict(base, angle_deg=angle, azimuth_deg=0)
    vector = rcwa.conical(**aligned)["fine"]
    for i, pol in enumerate("ps"):
        scalar = rcwa.solve(**aligned, polarization=pol)["fine"]
        close(unpack(vector["layer_absorption"])[:, i, i], scalar["layer_absorption"])
        for a, b in zip(vector["orders"], scalar["orders"]):
            close(unpack(a["jones"])[i, i], unpack(b["amplitude"]))
            close(unpack(a["jones"])[1-i, i], 0)

# Uniform two-film limit at arbitrary azimuth, independent thin-film recursion.
slabs = [dict(thickness_nm=85, n=[1.8, .07]), dict(thickness_nm=150, n=2.08)]
flat = dict(base, layers=[dict(segments=[[690, s["n"]]], thickness_nm=s["thickness_nm"])
                          for s in slabs])
uniform = rcwa.conical(**flat)
assert uniform["status"] == "within_tolerance"
for i, pol in enumerate("ps"):
    film = solve(dict(task="film", layers=slabs, polarization=pol, wavelength_nm=600,
                      angle_deg=23, incident_n=1.08, substrate_n=1.3))["result"]
    for key in "RTA":
        close(unpack(uniform["fine"][key])[i, i], film[key])

thick = rcwa.conical(**dict(base, layers=[dict(layers[0], thickness_nm=1e7)]))["fine"]
assert max(thick["layer_joule_error"]) < 1e-11
for change in (dict(harmonics=[0, 1]), dict(samples=[dict(layer=1, local_nm=99)]),
               dict(angle_deg=0, period_nm=600, incident_n=1),
               dict(layers=[dict(layers[0], segments=[[690, [1, -.001]]])])):
    try:
        rcwa.conical(**dict(base, **change))
    except ValueError:
        continue
    raise AssertionError(change)

for h in (2, 4, 8, 16):
    run = rcwa.conical(**dict(base, harmonics=[h//2, h]))
    f = run["fine"]
    J = next(unpack(o["jones"]) for o in f["orders"] if o["m"] == 0 and o["side"] == "T")
    absorption = (v.conj() @ unpack(f["A"]) @ v).real
    print("M, T0 ps, circular A, max change, Joule error", h, J[0, 1], absorption,
          run["max_change"], max(f["layer_joule_error"]))
    assert abs(J[0, 1]) > .001 and run["status"] == "unresolved"
