"""Optional integrated test with installed OS Optics and OS Physics."""
from copy import deepcopy
import numpy as np
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot, ValidationRequest
from os_optics.local.network import export_request_network
from os_photonics import port_load, hybrid_loop
from os_photonics.utilities import guide

case = guide("hybrid_loop")["example"]
case["physics_source"] = "OS Physics e719253"
case["settings"].pop("mechanics")
case["band"]["frequencies_Hz"] = ["194e12"]
drive = case["receiver"]
drive["lines"] = drive["lines"][:1]
reg = {k:drive[k] for k in ("channels","reference_planes_nm")}
lam = 299792458e9/194e12
p = ProjectSnapshot(components=(b.laser("A", wavelength_nm=lam, waist_radius_mm=.5,
    position=(0,0,20), direction=(1,0,0), power_W=.001),), observations=(
    b.observation_plane("D", position=(50,0,20), normal=(1,0,0), radius_mm=10.),))
net = export_request_network(ValidationRequest(project=p))
doc = net.model_dump(mode="json", by_alias=True)

def pairs(a):
    return np.stack((a.real,a.imag),axis=-1).tolist()

def matrix(a):
    return np.array(a) @ [1,1j]

# Launch both right-going polarizations and return with a swap and phase.
launch = np.eye(4)[2:]
collect = np.array([[0,0],[0,0],[0,1],[1j,0]])
link = dict(document=doc, columns=list(net.transfer_matrix.columns),
            rows=list(net.transfer_matrix.rows), frequency_Hz="194e12", launch=pairs(launch))

def model(weight):
    return port_load.optics(networks=[dict(link,collect=pairs(weight*collect))],
                            tolerance_nm=1e-7, **reg)

knots = [dict(load=model(w),temperature_K=t) for t,w in [(300,.6),(340,.2)]]
ref = collect @ launch * np.exp(2j*np.pi*50e6/lam)
mid = port_load.thermal(knots=knots, temperature_K=320, **reg)
np.testing.assert_allclose(matrix(mid["samples"][0]["S"]), .4*ref, atol=1e-8)
assert port_load.thermal(knots=knots,temperature_K=299,**reg)["uncovered"]
missing = deepcopy(knots)
missing[1]["load"]["samples"].clear()
assert port_load.thermal(knots=missing,temperature_K=310,**reg)["uncovered"]
assert port_load.thermal(knots=missing,temperature_K=300,**reg)["samples"]
case["settings"]["modal_return"] = dict(knots=knots,section=0,load_source="synthetic",max_condition=20)
hot = hybrid_loop.solve(**case)
assert hot["status"]=="converged", hot["status"]
result = hot["returned"]["modal_return"]
temp = result["thermal_load"]["temperature_K"]
assert temp == hot["history"][-1]["returned_K"][0] > 300
check = result["checks"][0]
np.testing.assert_allclose(matrix(check["returned"]), (.6-.01*(temp-300))*ref@matrix(check["outgoing"]),atol=4e-11)
print(temp,check["return_power"],check["residual_norm"])
link["frequency_Hz"] = "193e12"
assert model(.3)["uncovered"][0]["status"]=="wavelength_mismatch"
with np.testing.assert_raises(ValueError):
    model(1.1)
doc["wavelength_nm"] += 1
with np.testing.assert_raises(ValueError):
    model(.3)
doc["wavelength_nm"] -= 1
link["frequency_Hz"] = "194e12"
audit = port_load.trace(network=dict(link,collect=pairs((.6-.01*(temp-300))*collect)),
                        outgoing=check["outgoing"], tolerance_nm=1e-7, **reg)
np.testing.assert_allclose([r["amplitude"] for r in audit["returned"]],check["returned"],atol=1e-17)
assert abs(sum(audit[k] for k in ("unlaunched_W","network_deficit_W","uncollected_W"))
           -check["net_load_power"]) < 1e-18
