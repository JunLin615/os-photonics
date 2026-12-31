"""Arbitrary coherent branching, feedback and recombination, checked by dense solve."""
from pathlib import Path
import runpy
import json
import subprocess
import sys
import numpy as np
from os_photonics import process_feedback, process_table as pt

case = runpy.run_path(str(Path(__file__).with_name("process_cavity.py")))
bundle = case["bundle"]
# First four ports belong to X and Y, final two are external.
# Feed both fronts through a balanced splitter, recombine their reflections,
# and relay the rear outputs crosswise with distinct polarisation-independent delays.
P = np.zeros((6,6),complex)
P[:4:2,4:] = P[4:,:4:2] = np.array([[1,1],[1,-1]])/np.sqrt(2)
P[1,3],P[3,1] = np.exp(.21j),np.exp(.41j)
def encode(P):
    return [[[float(z.real),float(z.imag)] for z in row] for row in np.kron(P,np.eye(2))]
def path(i):
    return dict(case["path"]("R"),cavity=dict(matrix=encode(P),output=i))
cells = [pt.trace(bundle=bundle,paths=[path(i)])["cells"][0] for i in range(2)]
assert cells[0]["loads"]==cells[1]["loads"]
for dd in (-.02,0,.02):
    S = np.zeros((4,4),complex)
    for j,n in enumerate((2+.04j,1.4+.08j)):
        r,t,_ = case["airy"](n,80+dd)
        S[2*j:2*j+2,2*j:2*j+2] = [[r,t],[t,r]]
    x = np.linalg.solve(np.eye(4)-P[:4,:4]@S,P[:4,4])
    y = S@x
    output = abs(P[4:,:4]@y)**2
    losses = (abs(x)**2-abs(y)**2).reshape(2,2).sum(axis=1)
    assert abs(sum(output)+sum(losses)-1)<1e-13
    for j,cell in enumerate(cells):
        power, = cell["outputs"]
        load = cell["loads"]["XY"[j]]
        for v,w,(a,b) in [(output[j],power["power_W"],power["range_W"]),
                           (losses[j],load["layer_W"][0],load["layer_ranges_W"][0])]:
            assert a<=v*.001<=b
            if dd==0:
                assert abs(v*.001-w)<1e-17
    if dd==0:
        print("W",output*.001,losses*.001)
rows = [dict(id=str(i),limits_W=[0,.001],paths=[path(i)]) for i in range(2)]
hot = process_feedback.solve(**dict(case["request"],paths=[path(0)],rows=rows))
assert hot["status"]=="enclosed" and hot["transfer"]=="possible" and hot["acceptance"]=="unresolved"
offline = subprocess.check_output([sys.executable,"-IS",pt.__file__],
    input=json.dumps(dict(bundle=hot["bundle"],rows=rows)),text=True)
assert json.loads(offline)==hot["receiver"]
P[1,4] = .01
try:
    pt.trace(bundle=bundle,paths=[path(0)])
except ValueError as exc:
    assert "passive" in str(exc)
else:
    raise AssertionError("active coupler")
