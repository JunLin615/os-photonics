"""Installed loaded wave, DC charge and local heat controls. Synthetic inputs."""
import json
from math import pi, isclose
from subprocess import check_output
import sys
from unittest.mock import patch

import numpy as np

from os_photonics import tetra_mesh, tetra_network, tetra_ports, tetra_wave


def reject(func, message, **kw):
    try:
        func(**kw)
    except ValueError as exc:
        assert message in str(exc), str(exc)
    else:
        raise AssertionError(message)


# Constant fields on a PMC cube. Direct terminal equations in I with V=ZI.
mesh = tetra_mesh.box(axes_nm=[[0,100]]*3, regions=[[["test"]]])
profiles = 1e14*np.array([[1.,0,0],[.5,1.,0]])
eps0 = 1/(4e-7*pi*299792458**2)
omega = 2*pi*299792458/600e-9
Z = 1j*1e-21*(profiles@profiles.T)/(omega*eps0*(2+.3j))
gamma = np.array([[.1j,.4],[.25,-.2j]])
fixed = np.array([0,.002j])
eye = np.eye(2)
current = np.linalg.solve((eye-gamma)@Z + 50*(eye+gamma), 20*fixed)
voltage = Z@current
problem = dict(mesh=mesh, wavelength_nm=600, epsilon_r=[[2,.3]]*6,
               boundaries={k:"pmc" for k in mesh["boundaries"]}, reference_ohm=50,
               profiles_m2_inv={"x":[profiles[0].tolist()]*6, "y":[profiles[1].tolist()]*6},
               incident_sqrt_W={"y":[0,.002],"x":[0,0]},
               reflection=dict(y=dict(y=[0,-.2],x=[.25,0]),x=dict(y=[.4,0],x=[0,.1])))
with patch.object(tetra_wave,"prepare", wraps=tetra_wave.prepare) as prepare:
    ports = tetra_ports.solve(**problem)
    assert prepare.call_count == 1
np.testing.assert_allclose(np.array(ports["current_A"])@[1,1j],current,rtol=1e-12)
np.testing.assert_allclose(ports["net_W"],.5*(current.conj()*voltage).real,rtol=1e-12,atol=1e-20)
assert abs(ports["residual_W"]) < 1e-19
assert ports["loop_error_sqrt_W"] < 1e-18
print("analytic terminal W",ports["net_W"],ports["residual_W"])
reject(tetra_ports.solve,"passive",**dict(problem, reflection=dict(
    x=dict(x=[.9,0],y=[.9,0]),y=dict(x=[0,0],y=[0,0]))))
reject(tetra_ports.solve,"passive",**dict(problem,
    external_loads=[dict(cell=1,coupling=dict(x=[1,0],y=[0,0]))]))
reject(tetra_ports.solve,"unresolved",**dict(problem,
    profiles_m2_inv=dict.fromkeys("xy",problem["profiles_m2_inv"]["x"]),
    reflection=dict(x=dict(x=[-1,0],y=[0,0]),y=dict(x=[0,0],y=[-1,0]))))

# Photons of energy 2 eV, one microampere generation, 60 percent collection.
line = dict(wavelength_nm=6.62607015e-34*299792458*1e9/(2*1.602176634e-19),
            absorbed_W=[4e-6,2e-6],quantum_yield=[.5,0])
params = dict(lines=[line],collection_s=2e-9,recombination_s=3e-9,carrier_J_C=1.2,
              bias_V=.5,resistance_ohm=1e6,load_cell=1)
dc = tetra_network.convert(**params)
assert isclose(dc["current_A"],.6e-6,rel_tol=1e-14)
assert isclose(dc["carrier_C"][0],1.2e-15,rel_tol=1e-14)
assert isclose(dc["recombination_W"][0],.48e-6,rel_tol=1e-14)
np.testing.assert_allclose(dc["heat_W"],[3.94e-6,2.36e-6],rtol=1e-14)
assert abs(dc["residual_W"]) < 1e-20
reject(tetra_network.convert,"photon",**dict(params,carrier_J_C=2.1))
reject(tetra_network.convert,"voltage",**dict(params,resistance_ohm=3e6))

job = tetra_network.example()
r = json.loads(check_output([sys.executable,"-BI","-m","os_photonics.tetra_network"],
                            input=json.dumps(job).encode()))
assert r["status"]=="converged" and len(r["history"])>1
assert abs(r["system_residual_W"]) < 1e-19
assert r["external_unmapped_W"]==0
cold = tetra_network.solve(**dict(job,max_iterations=1,relaxation=1e-13))
assert cold["status"]=="unresolved"
for hot,initial in zip(r["lines"],cold["lines"]):
    p = hot["ports"]
    assert p["fixed_sqrt_W"]==initial["ports"]["fixed_sqrt_W"]
    assert p["incident_sqrt_W"]!=initial["ports"]["incident_sqrt_W"]
    assert p["net_W"][0]<0<p["net_W"][1]
    assert abs(p["residual_W"]) < 1e-19
    print(hot["wavelength_nm"],p["net_W"],p["external_loss_W"])
dc = r["detector"]
expected = np.sum([x["wave"]["absorbed_W"] for x in r["lines"]],axis=0)
for x in r["lines"]:
    p = x["ports"]
    b = np.array(p["outgoing_sqrt_W"])@[1,1j]
    tap = abs(.2j*b[0]+.3*b[1])**2
    expected[7] += tap
    expected[0] += p["external_loss_W"]-tap
expected += (job["detector"]["bias_V"]-dc["voltage_V"])*np.array(dc["collected_A"])
expected[1] += dc["load_W"]
np.testing.assert_allclose(r["heat_W"],expected,rtol=1e-13)
print(r["history"][-1],dc["current_A"],dc["bias_W"],dc["load_W"],r["system_residual_W"])
del job["detector"]
for line in job["lines"]:
    del line["quantum_yield"],line["external_cell"]
plain = tetra_network.solve(**job)
assert isclose(plain["external_unmapped_W"]+sum(plain["external_heat_W"]),
               sum(r["ports"]["external_loss_W"] for r in plain["lines"]),rel_tol=1e-13)
assert plain["external_unmapped_W"] > 0 and abs(plain["system_residual_W"]) < 1e-19
assert max(plain["thermal"]["node_K"]) < max(r["thermal"]["node_K"])

# Mixed scalar and tensor materials, including magnetic dissipation.
job = tetra_network.example()
film = job["materials"]["film"]
scalar = np.asarray(film["epsilon_r"])
tensor = np.einsum("twc,ij->twijc", scalar, np.eye(3))
film["epsilon_r"] = tensor.tolist()
equivalent = tetra_network.solve(**job)
np.testing.assert_allclose(equivalent["heat_W"],r["heat_W"],rtol=1e-12)
tensor[:,:,1,1,0] += .4
film["epsilon_r"] = tensor.tolist()
for line in job["lines"]:
    line["mu_r"] = [[1,.1]]*48
magnetic = tetra_network.solve(**job)
assert abs(magnetic["system_residual_W"]) < 1e-19
assert sum(magnetic["lines"][0]["wave"]["magnetic_W"]) > 0
dc = magnetic["detector"]
electric = sum(sum(x["wave"]["electric_W"]) for x in magnetic["lines"])
assert isclose(sum(dc["heat_W"]),electric+dc["bias_W"],rel_tol=1e-13)
tensor[0,0,0,0,1] = -1
film["epsilon_r"] = tensor.tolist()
reject(tetra_network.solve,"positive semidefinite",**job)
