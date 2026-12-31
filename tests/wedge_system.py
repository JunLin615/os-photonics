"""Cross-check continuous channel decisions against direct coherent sums."""
import numpy as np
from os_photonics import wedge, wedge_system
from os_photonics.utilities import guide

job = guide("wedge_system")["example"]
job["channels"].append(dict(id="monitor",port="R",weights=[.6,.8],max_W=.0001))
result = wedge_system.solve(**job)
assert result["status"] == "fail"
assert result["channels"]["monitor"]["status"] == "pass"
assert result["joint_pass"] == [[.421875,.5546875]]
assert result["feasible_witness"] == .421875
assert len(result["joint_undecided"]) == 2
print(result["joint_pass"],result["joint_fail"],result["joint_undecided"])
nodes = np.linspace(0,1,377)
direct = wedge.solve(**job["plate"],coherence=nodes.tolist())
for case in direct["cases"]:
    m = case["coherence"]
    accepted = True
    for ch in job["channels"]:
        r = result["channels"][ch["id"]]
        p = sum(w*b["slit_"+ch["port"]+"_W"] for w,b in zip(ch["weights"],case["by_beam"]))
        assert r["range_W"][0]<=p<=r["range_W"][1]
        assert abs(p-np.polynomial.polynomial.polyval(m,r["coefficients_W"]))<1e-17
        accepted &= ch.get("min_W",-np.inf)<=p<=ch.get("max_W",np.inf)
    if any(a<=m<=b for a,b in result["joint_pass"]):
        assert accepted
    if any(a<=m<=b for a,b in result["joint_fail"]):
        assert not accepted

inside = wedge_system.solve(**dict(job,coherence_range=[.43,.55]))
assert inside["status"] == "pass"
unknown = dict(id="uncalibrated",port="R",weights=[.8,None],min_W=0)
gap = wedge_system.solve(**dict(job,channels=[unknown,job["channels"][-1]]))
assert gap["status"] == "unknown" and gap["feasible_witness"] is None
assert gap["channels"]["uncalibrated"]["missing_beams"] == [1]
assert gap["joint_undecided"] == [[0,1]]
short = wedge_system.solve(**dict(job,plate=dict(job["plate"],returns=1)))
assert short["status"] == "unresolved" and short["joint_undecided"] == [[0,1]]
assert not short["joint_fail"]
# Both channels attainable separately but no common setting.
pump,signal,_ = job["channels"]
empty = wedge_system.solve(**dict(job,channels=[dict(pump,max_W=.000425), signal]))
assert empty["joint_fail"] == [[0,1]] and empty["feasible_witness"] is None

# Endpoint checks alone would miss this interior maximum.
a,b,_ = wedge_system._enclose(np.array([0,1,-1]),np.array([0.,1.]))
assert a[0]<=0 and b[0]>=.25
