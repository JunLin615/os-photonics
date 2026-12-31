"""Small dense oracle for matrix-free edge reaction with two-sided drive."""
from os_photonics.sheet_edges import solve
from os_photonics.utilities import guide
import numpy as np

case = guide("sheet_edges")["example"]
case.update(media_n=[1,1.17,1.4],collection_na=dict(front=.8,back=1.1),
            azimuth_nodes=12,radial_nodes=6)
case["waves"].append(dict(side="back",k_uv=[.27,-.43],E_uv_V_m=[[0,.7],[.2,-.4]]))
case["sheets"][1].update(offset_nm=[60,-70,150],pitch_nm=[90,70],
    impedance_ohm=[[[120,30],[210,-12],[180,0]],[[200,0],[220,-30],None]])
dense = solve(**case)
settings = dict(cycles=20,restart=3,rtol=1e-10)
out = solve(**case,iteration=settings)
print(out["steps"],out["relative_residual"],out["absorbed_W"])
assert out["steps"]>3
for sheet,target in zip(out["sheets"],dense["sheets"]):
    np.testing.assert_allclose(sheet["current_A_m"],target["current_A_m"],atol=1e-12)
for side in ("front","back"):
    np.testing.assert_allclose(out["collected_W"][side],dense["collected_W"][side],rtol=1e-9)
failed = solve(**case,iteration=dict(settings,cycles=1))
assert failed["status"]=="unresolved" and "sheets" not in failed
