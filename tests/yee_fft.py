"""Finite-source tensor FFT, damped contour, analytic shell and solid checks."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import yee3d, yee_current, yee_geometry

command = [sys.executable,"-BI","-m","os_photonics.yee_current"]
case = yee_current.example()
case.update(backend="fft",steps=18,gate=[6,17],fields=True,contour_samples=64,
            absorber=dict(vacuum_padding=19),rays=[[0,0,1],[1,0,0]],
            drives=[dict(d,J_A_m2=d["J_A_m2"][10:28]) for d in case["drives"]])
case["cells"][0]["lorentz"] = [dict(omega_rad_s=3e15,gamma_s_inv=5e14,delta_epsilon=.4)]
r = json.loads(subprocess.check_output(command,input=json.dumps(case).encode()))
assert r["request"]["gate"]==[6,17] and r["contour"]["converged"]
dense = yee_current.solve(**dict(case,backend="dense",contour_samples=None))
np.testing.assert_allclose(r["cell_dissipated_J"],dense["cell_dissipated_J"],rtol=1e-8)
for label in ("E_V_s_m","H_A_s_m"):
    for i in (0,1):
        a,b = [np.array(r[k][i]["planes"][0][label]) for k in ("pulse_maps","window_maps")]
        err = np.linalg.norm(a-b)/np.linalg.norm(a)
        print(label,i,err)
        assert err<1e-8
for a,b in zip(r["lines"][1:],dense["lines"][1:]):
    assert a["status"]=="computed"
    for name in case["modes"]:
        assert abs(complex(*a["pulse_minus_window"][name]))<1e-8
    for name in ("shell_V_s","cell_heat_J_Hz","source_J_Hz","radiated_J_Hz"):
        np.testing.assert_allclose(a["fine"]["energy"][name],b["fine"]["energy"][name],rtol=1e-7)

# Single x current, +z shell. The x edge lies at z=0.5 relative to cell zero.
one = dict(case,method="open",cells=[],drives=case["drives"][:1],contour_samples=None)
out = yee_current.solve(**one)
dt = out["dt_s"]
dx = case["pitch_nm"]*1e-9
for row in out["lines"][1:]:
    angle = np.pi*yee3d.C*dt/(row["wavelength_nm"]*1e-9)
    omega = 2*np.sin(angle)/dt
    t = omega*dx/yee3d.C
    history = one["drives"][0]["J_A_m2"]
    current = dt*sum(v*np.exp(2j*angle*(i+.5)) for i,v in enumerate(history))
    expected = 1j*current/(yee3d.EPS*omega)*dx*t**2/(4*np.pi)*np.exp(-1j*np.arcsin(t/2))
    energy = row["fine"]["energy"]
    np.testing.assert_allclose(complex(*energy["shell_V_s"][0][0]),expected,rtol=1e-12)
    assert energy["differential_J_Hz_sr"][1]==0
    assert abs(energy["residual_J_Hz"])<1e-6*energy["source_J_Hz"]

# Exceed both legacy edge counts with a sampled solid.
case = yee_current.example()
shape = [9,9,12]
crystal = dict(source="synthetic",valid_nm=[500,700],sigma_S_m=3000,
               epsilon_r=[[1.6,.1,0],[.1,1.7,0],[0,0,1.5]])
grid = yee_geometry.tensors(shape=shape,pitch_nm=50,materials=dict(a=crystal),samples=2,
    regions=[dict(material="a",kind="box",center_nm=[225,225,325],size_nm=[400,400,350])])
case.update(backend="fft",shape=shape,steps=24,cells=grid["cells"],nodes=24,
            drives=[dict(d,J_A_m2=d["J_A_m2"][:24]) for d in case["drives"]],
            wavelengths_nm=[550],planes=[dict(axis="z",index=11)],
            modes={k:dict(m,E=np.broadcast_to(np.array(m["E"])[:,:1,:1],(2,9,9,2)).tolist())
                   for k,m in case["modes"].items()})
r = yee_current.solve(**case)
q = r["lines"][0]["fine"]
e = q["energy"]
print(q["material_edges"],q["all_edges"],q["iterations"],q["relative_residual"],
      e["residual_J_Hz"]/e["source_J_Hz"],r["pulse_mass"])
assert q["material_edges"]>2048 and q["converged"]
assert min(e["cell_heat_J_Hz"])>0 and min(r["cell_dissipated_J"])>0
assert abs(e["residual_J_Hz"])<1e-7*e["source_J_Hz"]
bad = dict(yee_current.example(),method="open",backend="fft",max_iterations=1)
assert yee_current.solve(**bad)["lines"][1]["status"]=="unresolved"
with np.testing.assert_raises(ArithmeticError):
    yee_current.solve(**dict(bad,method="pulse"))
