"""Scattered absorption in finite lossy gaps, normal drive and reversal."""
from os_photonics.utilities import guide
from os_photonics.sheet_edges import solve
import numpy as np

job = dict(guide("sheet_edges")["example"],media_n=[1,2,1.5],gap_k=[.2])
r = solve(**job)
print(r["outgoing_W"],r["gap_scattered_loss_W"],r["balance_W"])
assert r["gap_scattered_loss_W"][0]>0
assert abs(r["balance_W"])<1e-12*r["extracted_W"]
# Transparent current limit via very high Z. Independent Airy field at both faces.
n = 2+.2j
phase = np.exp(.5j*np.pi*n)
b = (n-1.5)/(n+1.5)
a = 2/(1+n)/(1-(n-1)/(n+1)*b*phase**2)
z = 1e12
out = solve(**dict(job,sheets=[dict(s,impedance_ohm=[[[z,0]]*2]) for s in job["sheets"]]))
for field,s in zip([a*(1+b*phase**2),a*phase*(1+b)],out["sheets"]):
    np.testing.assert_allclose(complex(*s["current_A_m"][0])*z*2/3,field,rtol=1e-8)

sheets = job["sheets"]+[dict(job["sheets"][0],offset_nm=[35,-22,260])]
case = dict(job,sheets=sheets,media_n=[1,2,1.3,1.5],gap_k=[.2,.14])
inv = dict(case,n=1.5,media_n=case["media_n"][::-1],gap_k=case["gap_k"][::-1],
           waves=[dict(case["waves"][0],side="back")],
           sheets=[dict(s,offset_nm=[*s["offset_nm"][:2],-s["offset_nm"][2]]) for s in sheets[::-1]])
f = solve(**case)
g = solve(**inv,iteration=dict(cycles=3,restart=3,rtol=1e-11))
np.testing.assert_allclose(f["gap_scattered_loss_W"],g["gap_scattered_loss_W"][::-1],rtol=1e-10)
assert abs(g["balance_W"])<1e-11*g["extracted_W"]
