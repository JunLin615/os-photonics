"""Matched sheet drives, independent scalar reduction and analytic first step."""
import json
import subprocess
import sys
import numpy as np
from os_photonics import yee3d, yee_current

command = [sys.executable,"-BI","-m","os_photonics.yee_current"]
case = json.loads(subprocess.check_output(command+["--example"]))
assert case == yee_current.example()
r = json.loads(subprocess.check_output(command,input=json.dumps(case).encode()))
assert r["lines"][0]["status"]=="outside_common_band"
for row in r["lines"][1:]:
    print(row["wavelength_nm"],row["pulse_minus_open"],row["fine_minus_coarse"])
    assert abs(complex(*row["fine"]["channels"]["y"]["amplitude"])) > .002
    for name in case["modes"]:
        assert abs(complex(*row["pulse_minus_open"][name])) < .001
        assert abs(complex(*row["fine_minus_coarse"][name])) < 2e-6
        # Absolute complex amplitude checks also see a shared normalization error.
        for label in ("signal","reference"):
            def amplitude(method,channel):
                return complex(*row[method][label]["channels"][channel]["amplitude"])
            assert abs(amplitude("pulse",name)-amplitude("fine",name)) < .02*abs(amplitude("fine","x"))
assert min(r["cell_dissipated_J"])>0

# A shift of the entire current history multiplies each infinite-lattice
# field by exp(+i omega dt) without changing any modal transfer.
shift = dict(case,method="open",drives=[dict(d,J_A_m2=[0]+d["J_A_m2"][:-1]) for d in case["drives"]])
for a,b in zip(r["lines"][1:],yee_current.solve(**shift)["lines"][1:]):
    phase = np.exp(2j*np.pi*yee3d.C*r["dt_s"]/(a["wavelength_nm"]*1e-9))
    def z(row):
        return complex(*row["fine"]["signal"]["channels"]["x"]["amplitude"])
    np.testing.assert_allclose(z(a)*phase,z(b),rtol=1e-12)

# Rotated normal, two material neighbours with shared edges and a Lorentz pole.
cells = [dict(ijk=[1,1,k],epsilon_r=2.,sigma_S_m=3500,lorentz=[
    dict(omega_rad_s=3e15,gamma_s_inv=5e14,delta_epsilon=.4)]) for k in (2,3)]
planes = [dict(axis="y",index=3)]
modes = dict(x=dict(plane=0,direction="forward",E=np.broadcast_to(
    np.array([[[[0,0]]],[[[1,0]]]]),(2,6,4,2)).tolist()))
study = dict(case,cells=cells,planes=planes,modes=modes,wavelengths_nm=[550],fields=True)
a = yee_current.solve(**study)
b = yee3d.solve(**{k:study[k] for k in ("source","shape","pitch_nm","steps","courant",
                    "drives","cells","absorber")},probes=[],
                plane_readout=dict(planes=planes,wavelengths_nm=[550]))
for key in ("E_V_s_m","H_A_s_m"):
    np.testing.assert_allclose(a["pulse_maps"][1]["planes"][0][key],
                               b["plane_spectrum"]["gates"][0]["planes"][0][key],
                               rtol=1e-10,atol=1e-30)
np.testing.assert_allclose(a["cell_dissipated_J"],[c["dissipated_J"] for c in b["cells"]],rtol=1e-12)

# An x edge touching one anisotropic voxel with no magnetic field.
# Diagonal epsilon yields E(dt) = -dt J/(EPS epsilon_x); the adjacent
# vacuum cell averages one of four parallel edges and two clock samples.
short = dict(case,steps=1,drives=[dict(axis="x",ijk=[1,1,1],J_A_m2=[1.])],
             method="pulse",cells=[dict(ijk=[1,1,1],epsilon_r=np.diag([5,2,3]).tolist(),
                 sigma_S_m=0)],planes=[dict(axis="z",index=0)],fields=True)
first = yee_current.solve(**short)
dt = first["dt_s"]
expected = -dt**2/(8*yee3d.EPS*2)*np.exp(1j*np.pi*yee3d.C*dt/550e-9)
x = first["pulse_maps"][1]["planes"][0]["E_V_s_m"][0][0][1][0]
np.testing.assert_allclose(complex(*x),expected,rtol=1e-13)
for bad in ([[1,1,0],[0,1,0],[0,0,1]],np.diag([1,1,.1]).tolist()):
    short["cells"][0]["epsilon_r"] = bad
    with np.testing.assert_raises(ValueError):
        yee_current.solve(**short)
