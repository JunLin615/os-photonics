"""Synthetic local work and registered thermal feedback, installed package."""
import json
import subprocess
import sys

import numpy as np
from os_photonics import yee_volume as volume, yee_stack, open3d, yee_modes
from os_photonics.yee3d import MU,C

cmd = [sys.executable,"-BI","-m","os_photonics.yee_volume"]
job = json.loads(subprocess.check_output(cmd+["--example"]))
job["grid"].update(shape=[5,5,6],faces={"z+":dict(temperature_K=310)})
job["laws"][0].update(expansion_per_K=.025)
out = json.loads(subprocess.check_output(cmd,input=json.dumps(job).encode()))
assert out["status"]=="converged"
assert [r["layers"][0]["cells"] for r in out["history"][:2]]==[3,4]
print("synthetic warm bath",out["history"][-1])
m = out["mapping"]
np.testing.assert_allclose(m["mapped_W"]+m["unassigned_W"]+m["vacuum_W"]+m["balance_W"],
                           m["source_W"],rtol=1e-12)
# Independent plane balance. With insulated sides and constant k, each
# interface carries the cumulative input above it, even off axis.
g = m["grid"]
dx,dy,dz = g["spacing_m"]
q = np.array(g["generation_W_m3"]).reshape(6,5,5).mean(axis=(1,2))
drop = np.cumsum(q)*dz**2/g["k_W_mK"]
drop[-1] /= 2
means = np.array(out["thermal"]["temperature_K"]).reshape(6,5,5).mean(axis=(1,2))
np.testing.assert_allclose(means-310,np.cumsum(drop[::-1])[::-1],atol=1e-10,rtol=1e-9)
# Independent box overlaps for every source and target voxel.
v = out["volume"]
expected = np.zeros((6,5,5))
for k,j,i in np.ndindex(8,8,8):
    a = np.array(v["origin_m"])*1e9+50*np.array([i,j,k])
    fractions = []
    for start,d,n,l in zip(g["origin_m"],g["spacing_m"],g["shape"],a):
        ends = (start+d*np.arange(n+1))*1e9
        fractions.append(np.diff(np.clip(ends,l,l+50))/50)
    expected += np.einsum("i,j,k->kji",*fractions)*v["heat_J_Hz"][k][j][i]*1e22
np.testing.assert_allclose(expected.ravel(),np.array(g["generation_W_m3"])*dx*dy*dz,rtol=1e-12)
clipped = volume.steady(**dict(job,grid=dict(job["grid"],shape=[2,3,3])))
assert clipped["status"]=="incomplete_coverage" and clipped["mapping"]["missed_grid_W"]>0

# Move a fictitious boundary through a homogeneous half space. Verify
# whole-plane heat independently by depth flux and local work via the
# transmitted dyad evaluated at the twelve edge sites per cell.
case = job["case"]
medium = case["layers"][-1]
opts = dict(first=[0,0],shape=[3,2],weights=job["weights"])
single = dict(case,layers=[medium],depths_cells=[1,2,3,4])
bank = yee_stack.freeze(**single)
bare = volume.resolve(bank=bank,**opts)
split = dict(case,layers=[dict(medium,cells=1),dict(medium,cells=2),medium],depths_cells=[1])
moved = volume.resolve(bank=yee_stack.freeze(**split),**opts)
np.testing.assert_allclose(moved["heat_J_Hz"],bare["heat_J_Hz"],rtol=1e-12)
parts = np.add(moved["window_J_Hz"],moved["outside_J_Hz"])
depth = bare["summary"]["energy"]["drive"]["depth_heat_J_Hz"]
np.testing.assert_allclose(parts,[depth[0],sum(depth[1:3]),depth[3]],rtol=1e-11)
print("whole plane J/Hz",parts)
s = bank["payload"]["state"]
keys = [(tuple(pos),axis) for pos,axis in s["keys"]]
moments = yee_modes._complex(s["joint"])@yee_modes._complex([opts["weights"][n] for n in s["names"]])
link = yee_stack._background(s["t"],case["nodes"],[medium],case["interface"]-.5)
factor = 2*s["center"]*s["t"]*(50e-9)**2/(MU*C)
for k,j,i in [(0,1,2),(3,0,1)]:
    sites = list(open3d._edges([i,j,k+case["interface"]]))
    field = link.substrate(keys,sites,moments[:,None])
    local = factor*.4*np.vdot(field,field).real/4
    np.testing.assert_allclose(bare["heat_J_Hz"][k][j][i],local,rtol=1e-12)
