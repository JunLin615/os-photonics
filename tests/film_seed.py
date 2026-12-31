"""Four independent synthetic coating families through process, holdout and system."""
from math import sqrt, pi, cos, sin
from os_photonics.film_seed import solve
from os_photonics.utilities import guide

job = guide("film_seed")["example"]
assert solve(**job)["design"]["result"]["feasible"]==["6"]
H,L = ["H",1],["L",1]
job["materials"]["A"] = dict(n=sqrt(1.5),bounds_nm=[50,200])
job["materials"]["B"] = dict(n=sqrt(1.5*(3+sqrt(8))),bounds_nm=[30,100])
job.update(tick_nm=None,scenarios=[dict(id="thin",relative=-.01)])

def reflect(pattern,w,substrate):
    # Independent optical admittance recursion at normal incidence.
    y = substrate
    for label,q in reversed(pattern):
        n = job["materials"][label]["n"]
        phase = q*pi/2*600/w
        c,s = cos(phase),1j*sin(phase)
        y = (y*c+n*s)/(c+y*s/n)
    return abs((1-y)/(1+y))**2

for name,pattern,lo,hi,substrate in [
        ("AR",[["A",1]],0,.001,1.5),("HR",[H,L]*6,.98,1,1.5),
        ("splitter",[["B",1]],.49,.51,1.5),
        ("narrow",[H,L]*5+[["H",2]]+[L,H]*5,0,.001,1)]:
    def sample(w):
        return dict(wavelength_nm=w,angle_deg=0,polarization="s",weight=1)
    def measure(w,split):
        return dict(id=split,specimen="part",source="synthetic admittance",kind="synthetic",
                    instrument="ideal",split=split,quantity="R",value=reflect(pattern,w,substrate),
                    sigma=.001,samples=[sample(w)])
    targets = [dict(id=d,quantity="R",direction=d,limit=t,reduction="worst",
                    weight=1,samples=[sample(600)]) for d,t in [("max",lo),("min",hi)]]
    bands = [dict(id="center",quantity="R",min=lo,max=hi,
                  rays=[dict(sample(600),power_W=.001)])]
    if name=="narrow":
        bands.append(dict(id="stop",quantity="T",max=.05,
                          rays=[dict(sample(w),power_W=.0005) for w in (580,620)]))
    receiver = dict(source="synthetic independent scans",calibration=dict(delta_chi2=1,
        specimens=[dict(id="part",source="synthetic",use_product=True)],
        observations=[measure(551,"fit"),measure(613,"holdout")]),
        max_fit_chi2=4,max_holdout_chi2=4,bands=bands)
    for b in bands:
        for ray in b["rays"]:
            del ray["weight"]
    r = solve(**dict(job,stack=dict(substrate_n=substrate),targets=targets,receiver=receiver,
                     recipes=[dict(id=name,wavelength_nm=600,angle_deg=0,quarters=pattern)]))
    product = r["batch"]["result"]["products"][0]
    assert product["status"]=="pass"
    assert product["fit"]==product["holdout"]=="pass"
    assert abs(product["bands"][0]["known_R_W"]-.001*reflect(pattern,600,substrate))<1e-15
    print(name,product["bands"][0]["known_R_W"],product["fit"],product["holdout"])

# Oblique synthesis with a dispersive layer and a process tick.
job["materials"]["L"]["n"] = dict(source="synthetic",samples=[[500,1.6,0],[700,1.4,0]])
job["recipes"] = [dict(id="AR",angle_deg=30,wavelength_nm=600,quarters=[L])]
oblique = solve(**dict(job,tick_nm=.5))
assert abs(oblique["details"][0]["ideal_nm"][0]-150/sqrt(2))<1e-12
assert oblique["design"]["input"]["candidates"][0]["stack"]["layers"][0]["thickness_nm"]==106
