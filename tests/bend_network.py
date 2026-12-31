"""Synthetic native free path returning a selected beam into a different guide mode."""
import numpy as np
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot, ValidationRequest
from os_optics.local.network import export_request_network
from os_photonics import solve, space_bend

def pairs(x):
    return np.stack((x.real,x.imag),axis=-1).tolist()

def matrix(x):
    return np.array(x) @ [1,1j]

lam = 299792458e9/194e12
pec = solve(dict(task="vectorchannel",wavelength_nm=lam,index_grid=[[1.5]*5]*4,
                 spacing_nm=250,count=2))["result"]
spot = dict(waist_nm=[250,250],center_nm=[180,120],polarization=[[1,0],[0,0]])
corner = dict(pitch_nm=50,shape=[32,28],right_spots=[spot])
path = dict(boxes=[pec,pec],modes=["TE10"],up=[0,1,0],
            points_nm=[[0,0,0],[0,0,1000],[350,250,2100]],incident=[[1,0],[0,.3]])
def run(**kwargs):
    return space_bend.path(**path,corners=[dict(corner,**kwargs)])["bends"][0]

free = run()
names = ["left/omitted/1","right/omitted/1","right/spot/0"]
assert free["auxiliary"] == names
project = ProjectSnapshot(components=(b.laser("A", wavelength_nm=lam,waist_radius_mm=.5,
    position=(0,0,20),direction=(1,0,0),power_W=.001),),observations=(
    b.observation_plane("D",position=(50,0,20),normal=(1,0,0),radius_mm=10.),))
net = export_request_network(ValidationRequest(project=project))
launch = np.array([[0,0,1],[1,0,0]])
collect = np.array([[.5j,0],[0,0],[0,.3]])
link = dict(document=net.model_dump(mode="json",by_alias=True),
            columns=list(net.transfer_matrix.columns),rows=list(net.transfer_matrix.rows),
            frequency_Hz="194e12",launch=pairs(launch),collect=pairs(collect))
network = dict(link=link,tolerance_nm=1e-7,channels=names)
loaded = run(network=network)
r = matrix(loaded["received"])
L = np.exp(2j*np.pi*50e6/lam)*collect@launch
np.testing.assert_allclose(matrix(loaded["returned"]),L@r,atol=1e-10)
assert np.linalg.norm(r-matrix(free["received"])) > 1e-5
# Recover the auxiliary response to each unit return from scalar closures.
# With a matched diagonal the outgoing value at the driven port is unchanged.
open_r = matrix(free["received"])
A = np.column_stack([(matrix(run(returns=pairs(e))["received"])-open_r)/open_r[i]
                     for i,e in enumerate(np.eye(3))])
series = open_r.copy()
for _ in range(50):
    series = open_r+A@L@series
np.testing.assert_allclose(r,series,atol=1e-10)
native = loaded["native"]
loss = sum(native[k] for k in ("unlaunched_W","network_deficit_W","uncollected_W"))
np.testing.assert_allclose(loss,loaded["omitted_W"]+loaded["spot_W"],atol=1e-14)
print(loaded["omitted_W"],loaded["spot_W"],loss, np.linalg.norm(r-series))
for bad in (dict(channels=names[::-1]), dict(link=dict(link,frequency_Hz="195e12"))):
    with np.testing.assert_raises(ValueError):
        run(network=dict(network,**bad))
