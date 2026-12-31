"""Synthetic two-polarization pupils, remote miter and native optical feedback."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import solve, space_bend, space_link
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot, ValidationRequest
from os_optics.local.network import export_request_network


def pairs(x):
    return np.stack((x.real,x.imag), axis=-1).tolist()


def matrix(x):
    return np.array(x) @ [1,1j]


x = np.arange(8)
a = np.exp(2j*np.pi*x/8)[None,None,:,None]*np.eye(2)[:,None,None,:]/np.sqrt(8)
b_modes = np.array([[1,1j],[1j,1]])@a.conj().reshape(2,-1)/np.sqrt(2)
case = dict(a=pairs(a), b=pairs(b_modes.reshape(a.shape)), pitch_nm=250,
            wavelength_nm=1000, distance_nm=1500, padding=0, incident=pairs(np.ones(4)))
out = space_link.propagate(**case)
expected = np.exp(2j*np.pi*1.5*np.sqrt(.75))*np.array([[1,1j],[1j,1]])/np.sqrt(2)
np.testing.assert_allclose(matrix(out["forward"]),expected,atol=1e-14)
np.testing.assert_allclose(matrix(out["reverse"]),expected.T,atol=1e-14)
result = subprocess.check_output([sys.executable,"-I","-m","os_photonics.space_link"],
                                 input=json.dumps(case),text=True)
assert json.loads(result) == out
with np.testing.assert_raises(ValueError):
    space_link.propagate(**dict(case, window_b=[[1.1]*8]))

lam = 299792458e9/194e12
pec = solve(dict(task="vectorchannel",wavelength_nm=lam,index_grid=[[1.5]*5]*4,
                 spacing_nm=250,count=2))["result"]
spot = dict(waist_nm=[400,500],center_nm=[180,120],polarization=[[1,0],[0,.5]])
field = np.ones((16,20,2),complex)
field[...,0] *= np.exp(1j*np.arange(20))
spots = [spot,dict(field=pairs(field))]
corner = dict(pitch_nm=100,shape=[20,16])
path = dict(boxes=[pec]*4,modes=["TE10"],up=[0,1,0],
            points_nm=[[0,0,0],[0,0,1000],[350,250,2100],[500,300,3000],[200,300,4000]],
            incident=[[1,0],[0,.3]], corners=[dict(corner,right_spots=spots),corner,
                                              dict(corner,left_spots=spots)])
free = space_link.path(**path,links=[])
np.testing.assert_allclose(matrix(free["outgoing"]),
                           matrix(space_bend.path(**path)["outgoing"]),atol=1e-13)
link = dict(a=[0,"right"],b=[2,"left"],distance_nm=2300,padding=28,offset_nm=[32,-61],
            window_b=[[.9]*17+[0]*3]*16)
project = ProjectSnapshot(components=(b.laser("A", wavelength_nm=lam,waist_radius_mm=.5,
    position=(0,0,20),direction=(1,0,0),power_W=.001),),observations=(
    b.observation_plane("D",position=(50,0,20),normal=(1,0,0),radius_mm=10.),))
net = export_request_network(ValidationRequest(project=project))
native = dict(document=net.model_dump(mode="json",by_alias=True),
              columns=list(net.transfer_matrix.columns),rows=list(net.transfer_matrix.rows),
              frequency_Hz="194e12",launch=pairs(np.eye(2)),collect=pairs(.3*np.eye(2)[::-1]))
names = ["2/right/omitted/1","0/left/omitted/1"]
network = dict(link=native,tolerance_nm=1e-7,channels=names)
report = space_link.path(**path,links=[link],networks=[network])
json.dumps(report,allow_nan=False)
ids = [report["channels"].index(key) for key in names]
np.testing.assert_allclose(matrix(report["local_in"])[ids],
    .3*np.exp(2j*np.pi*50e6/lam)*matrix(report["local_out"])[ids[::-1]],atol=1e-10)
L = report["links"][0]
loss = sum(item["unmatched_W"] for item in report["bends"])+sum(report["unlinked_W"].values())
for row in L.values():
    assert row["unresolved_mode_W"] > 0 and row["outside_W"] > 0
    loss += sum(row[key] for key in ("launch_stop_W","spectral_deficit_W","outside_W",
                                     "receiver_stop_W","unresolved_mode_W"))
loss += sum(report["native"][0][key] for key in
            ("unlaunched_W","network_deficit_W","uncollected_W"))
np.testing.assert_allclose(loss,1.09-np.linalg.norm(matrix(report["outgoing"]))**2,atol=1e-13)
assert report["residual_sqrt_W"] < 1e-13
single = space_link.path(**path,links=[link])
np.testing.assert_allclose(matrix(single["S"]),matrix(single["S"]).T,atol=1e-13)
assert np.linalg.norm(matrix(single["S"])-matrix(free["S"])) > 1e-7
with np.testing.assert_raises(ValueError):
    space_link.path(**path,links=[link,link])
print(loss,report["residual_sqrt_W"], L)

# Register the same auxiliary banks on unequal poses, close with native feedback.
panes = [dict(bank=[0,"right"],center_nm=[0,0,0],axes=np.eye(3).tolist()),
         dict(bank=[2,"left"],center_nm=[1500,0,10000],
              axes=[[.8,0,.6],[0,-1,0],[.6,0,-.8]])]
shared = space_link.path(**path, links=[], fields=[dict(windows=panes)], networks=[network])
audit = shared["fields"][0]
assert 0 < audit["max_intercept_fraction"] < 1
deficit = audit["uncaptured_W"]+sum(w["unresolved_mode_W"] for w in audit["windows"])
deficit += sum(item["unmatched_W"] for item in shared["bends"])+sum(shared["unlinked_W"].values())
deficit += sum(shared["native"][0][key] for key in
               ("unlaunched_W","network_deficit_W","uncollected_W"))
np.testing.assert_allclose(deficit,1.09-np.linalg.norm(matrix(shared["outgoing"]))**2,atol=1e-13)
assert np.linalg.norm(matrix(shared["S"])-matrix(space_link.path(**path,links=[],networks=[network])["S"])) > 1e-9
print("posed field deficit", deficit, shared["residual_sqrt_W"])

# Shared guide banks referenced to native poses with a thin transmitting stop.
bench = ProjectSnapshot(components=(
    b.laser("A", wavelength_nm=lam,position=(0,0,0),direction=(1,0,0)),
    b.npbs("B", position=(.01,0,0),normal=(1,0,0))),
    observations=(b.observation_plane("C",position=(.02,0,0),normal=(1,0,0)),))
group = dict(project=bench, windows=[
    dict(bank=[0,"right"],anchor=["component","A"]),
    dict(bank=[2,"left"],anchor=["observation","C"],local_axes=np.diag([1,-1,-1]).tolist())],
    screens=[dict(anchor=["component","B"], pitch_nm=450, shape=[4,4],
                  scattering=pairs(.7*np.roll(np.eye(4),2,axis=0)))])
masked = space_link.path(**path, links=[], fields=[group])
audit = masked["fields"][0]
assert audit["screen_deficit_W"] > 0
np.testing.assert_allclose(audit["screen_deficit_W"],
                           .51*sum(audit["screens"][0]["incident_W"]), atol=1e-14)
deficit = audit["uncaptured_W"] + audit["screen_deficit_W"]
deficit += sum(w["unresolved_mode_W"] for w in audit["windows"])
deficit += sum(item["unmatched_W"] for item in masked["bends"])+sum(masked["unlinked_W"].values())
np.testing.assert_allclose(deficit,1.09-np.linalg.norm(matrix(masked["outgoing"]))**2,atol=1e-13)
print("masked", deficit, audit["screen_deficit_W"], audit["screen_residual_sqrt_W"])
