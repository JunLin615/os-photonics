"""Coherent Gaussian partition, graded coatings and shifted footprints."""
from os_photonics import wedge
from os_photonics.utilities import guide

job = guide("wedge")["example"]
job.update(samples=96,returns=2,layers=[dict(n=2,thickness_nm=70),dict(n=1.4,thickness_nm=60)],
           back_layers=[dict(n=[1.85,.03],thickness_nm=100)],beams=job["beams"][:1])
profile = dict(source="synthetic gradient",x_nm=[-300000,300000],
               thickness_nm=[[70,60,100]]*2,beamlets=21,width_ratio=.6)
def values(**options):
    data = wedge.solve(**dict(job,**options))
    return [r[key] for r in data["cases"] for key in ("slit_R_W","slit_T_W")]
def change(a,b):
    return max(abs(x-y) for x,y in zip(a,b))
flat = values()
uniform = values(profile=profile)
print(flat,change(flat,uniform))
assert change(flat,uniform)<1e-10
profile.update(thickness_nm=[[40,75,150],[100,45,50]])
graded = values(profile=profile)
refined = values(profile=dict(profile,beamlets=31))
print(graded,change(graded,refined))
assert change(flat,graded)>1e-7 and change(graded,refined)<1e-10
def flip(pair):
    return [-pair[1],-pair[0]]
mirror = values(profile=dict(profile,thickness_nm=profile["thickness_nm"][::-1]),
                slit_R_nm=flip(job["slit_R_nm"]),slit_T_nm=flip(job["slit_T_nm"]),
                beams=[dict(job["beams"][0],angle_deg=-12)],wedge_deg=-job["wedge_deg"])
assert change(graded,mirror)<1e-15
try:
    values(profile=dict(profile,x_nm=[-150000,150000]))
except ValueError as exc:
    assert "covering" in str(exc)
else:
    raise AssertionError("unregistered return accepted")

# Extra CSV sites supply gradients without becoming acceptance sites.
from os_photonics import wedge_lot
lot = guide("wedge_lot")["example"]
lot["spec"]["conditions"].update(samples=64,returns=1,beams=job["beams"][:1])
lot.update(observations=[],channels=[dict(id="green",weights=[1],port="T",min_W=0)])
csv = lot["thickness_csv"].splitlines()[0]+"\nC,-1,0,1,0,H,71\nC,-1,0,1,1,L,88\nD,2,0,1,0,H,80\nD,2,0,1,1,L,94\n"
report = wedge_lot.solve(**lot,profile=dict(thickness_csv=csv,beamlets=21,width_ratio=.6))
assert set(report["sites"])=={"A","B"} and report["provenance"]["profile_sha256"]
site = report["sites"]["B"]
assert site["media_by_beam"][0]["profile"]["x_nm"]==[-2e6,-1e6,0,1e6]
assert site["media_by_beam"][0]["profile"]["thickness_nm"][2]==[77,92]
print(report["system"])
