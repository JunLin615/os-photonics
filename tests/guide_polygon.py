"""Swept thermal contact on a nonplanar guide joint, projected area check."""
from pathlib import Path
import runpy
import numpy as np
from os_photonics import hybrid_loop
from os_photonics.hybrid_heat import axial_contacts

case = runpy.run_path(str(Path(__file__).with_name("guide_joint_sweep.py")))["case"]
case["physics_source"] = "os-physics 0084ecb"
settings = case["settings"]
settings.update(transverse=True,section_k_W_mK=[[2,1],[3,1]],
                contact_patches=[dict(boundary=1,column_ji=[0,0],
                                      resistance_m2K_W=1e-7,max_shift_m=65e-9)])
result = hybrid_loop.solve(**case)
assert result["status"]=="converged",result["status"]
history = result["history"]
initial,last = [row["contacts"][0] for row in (history[0],history[-1])]
assert initial["polygon_m"]!=last["polygon_m"] and history[-1]["contacts_settled"]
assert last["physical_z_m"]==result["report"]["relief"]["joints_nm"][0][0][0]*1e-9
mix = result["mapping"]["thermal_mix"]
k = mix["k_W_mK"]
area = 0.
for i,j,r in mix["contacts"]:
    bulk = 65e-9*(1/k[i]+1/k[j])
    area += (1/(bulk+r)-1/bulk)/(1/(bulk+1e-7)-1/bulk)*150**2
a,b,c,d = np.array(last["polygon_m"])*1e9
expected = abs(np.linalg.det([c-a,d-b]))/2
print(initial,last,area,expected)
np.testing.assert_allclose(area,expected,rtol=1e-12)
with np.testing.assert_raises(ValueError):
    axial_contacts(settings["target"],k,[last,last])
