"""Installed JSON chain and independent oblique simplex power/temperature control."""
import json
from math import pi, isclose
from subprocess import check_output
import sys

from os_photonics import workflow

cmd = [sys.executable,"-BI","-m","os_photonics.workflow"]
job = json.loads(check_output(cmd+["--example","tetra"]))
out = json.loads(check_output(cmd,input=json.dumps(job).encode()))["results"]
assert out["status"] == "converged"
assert len(out["lines"]) == 2 and len(out["history"]) > 1
assert out["history"][-1]["heat_W"] > out["history"][0]["heat_W"]
assert isclose(sum(out["region_heat_W"].values()),out["thermal"]["fixed_out_W"],rel_tol=1e-12)
print(out["history"][-1],out["region_heat_W"])

args = job["steps"][1]["arguments"]
args.update(max_iterations=1,relaxation=1e-12)
assert workflow.solve(**job)["results"]["status"] == "unresolved"

# Oblique two-medium bipyramid in micrometres. All five vertices thermostated.
text = """$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
5
10 0 0 0
20 .12 0 0
30 .01 .09 0
40 .02 .02 .05
50 .01 .04 -.08
$EndNodes
$Elements
8
1 2 2 1 1 10 20 40
2 2 2 1 1 10 30 40
3 2 2 1 1 20 30 40
4 2 2 1 1 10 20 50
5 2 2 1 1 10 30 50
6 2 2 1 1 20 30 50
7 4 2 2 2 10 20 30 40
8 4 2 3 3 10 20 30 50
$EndElements
"""
job["steps"][0].update(call="tetra_mesh.load",arguments=dict(text=text,scale_nm=1000))
eps0 = 1/(4e-7*pi*299792458**2)
omega = 2*pi*299792458/600e-9
materials, currents, powers = {},{},[]
for name, e, h in [("2",2+.2j,50),("3",3+.4j,80)]:
    materials[name] = dict(source="synthetic",temperature_K=[280,320],wavelength_nm=[500,700],
                           epsilon_r=[[[e.real+x,e.imag+y] for x in [-.5,.5]]
                                      for y in [-.1,.1]],conductivity_W_mK=1.)
    # J = i omega eps E, with E = (1e5,0,0). Two coherent drives.
    j = 1j*omega*eps0*e*1e5
    currents[name] = [[j.real/2,j.imag/2],[0,0],[0,0]]
    powers.append(.5*omega*eps0*e.imag*1e10*120*90*h*1e-27/6)
args.update(materials=materials,drives=[dict(wavelength_nm=600,regions_A_m2=currents),
             dict(wavelength_nm=600,current_A_m2=list(currents.values()))],
            thermal={"1":dict(temperature_K=300)},optical={"1":"pmc"},
            background_W=[1e-9,0],initial_K=[295,310],max_iterations=2,relaxation=1.)
job.update(select_spool=True,spool_bytes=100000)
result = workflow.solve(**job)["results"]
assert result["status"]=="converged"
wave = result["lines"][0]["wave"]
for x,y in zip(wave["absorbed_W"],powers):
    assert isclose(x,y,rel_tol=1e-12)
assert isclose(result["thermal"]["fixed_out_W"],sum(powers)+1e-9,rel_tol=1e-12)
print("simplex W",powers)
for key, value in [("initial_K",321),("drives",[dict(wavelength_nm=710,regions_A_m2=currents)])]:
    invalid = dict(job, steps=[job["steps"][0],dict(job["steps"][1],arguments={**args,key:value})])
    try:
        workflow.solve(**invalid)
    except ValueError as exc:
        assert "outside material table" in str(exc)
    else:
        raise AssertionError(key)

# Uniform medium. Two overlapping current profiles give an analytic full Z.
import numpy as np
from os_photonics import tetra_ports, tetra_mesh
mesh = tetra_mesh.load(text=text,scale_nm=1000)
p = np.array([[1,0,0],[.5,1,0]])*1e14
z = 1j*(p@p.T)*(120*90*130*1e-27/6)/(omega*eps0*(2+.3j))
a = np.array([.001,.002j])
current = np.linalg.solve(z+50*np.eye(2),2*np.sqrt(100)*a)
port = tetra_ports.solve(mesh=mesh,wavelength_nm=600,epsilon_r=[[2,.3]]*2,
                          boundaries={"1":"pmc"},reference_ohm=50,
                          profiles_m2_inv={"x":[p[0].tolist()]*2,"skew":[p[1].tolist()]*2},
                          incident_sqrt_W={"x":[.001,0],"skew":[0,.002]})
np.testing.assert_allclose(np.array(port["impedance_ohm"])@[1,1j],z,rtol=1e-12)
np.testing.assert_allclose(np.array(port["current_A"])@[1,1j],current,rtol=1e-12)
assert port["largest_singular_value"] < 1 and abs(port["residual_W"]) < 1e-19
assert isclose(sum(port["net_W"]),sum(port["wave"]["absorbed_W"]),rel_tol=1e-12)
print("port work",port["net_W"],port["residual_W"])

# Global refinement preserves current density, splits cell powers by volume.
fine = tetra_mesh.refine(mesh=mesh)
assert fine["parent"] == [0]*8+[1]*8
args["drives"][1]["current_A_m2"] = [list(currents.values())[i] for i in fine["parent"]]
args["background_W"] = [args["background_W"][i]/8 for i in fine["parent"]]
args["initial_K"] = 300
args["mesh"] = fine["mesh"]
# Keep epsilon fixed for the analytic manufactured solution after adding internal nodes.
for m in materials.values():
    m["epsilon_r"] = [np.mean(m["epsilon_r"],axis=0).tolist()]*2
fine_result = workflow.solve(steps=[job["steps"][1]])["results"]["device"]
np.testing.assert_allclose(fine_result["lines"][0]["wave"]["absorbed_W"],
                           np.repeat(powers,8)/8,rtol=1e-11,atol=0)
