"""Recover signed force bounds from fixed upper-force search weights."""
from os_photonics.utilities import guide
from os_photonics.slit_direction import interval, _force, _coefficients
from os_photonics.slit_solve import _compare
from radial_reference import reference


def challenge():
    example = guide("slit_force")["example"]
    q = example["study"]
    report = _coefficients(532,142.08,[1.5,.01],12,.02,q["index_radius"])
    c,r,d,expenses = _force(report,532,1j,1000)
    err = sum(expenses.values())
    print("force, radius, index, remainder",c,r,d,expenses,flush=True)
    worst = 0.
    for side,u in [(0,0)]+[(s,v) for s in (-1,1) for v in (1,-1,1j,-1j)]:
        f = reference(532,142.08+side*.02,0,mean=1.5+.01j+q["index_radius"]*u)["force"]
        diff = abs(f-c-r*side-(d*u).real)
        if diff>err or (side==0 and diff>1e-28):
            raise ArithmeticError("independent force escaped")
        worst = max(worst,diff)
    print("largest force defect",worst,flush=True)
    shared = {k:"common" for k in example["candidate"]["groups"]}
    for g in (False,True):
        for a in (False,True):
            test = dict(q,gain_links=shared if g else None,offset_links=shared if a else None)
            scale = 1e22
            window = ([scale*r,scale*d.real,-scale*d.imag],-scale*c,10-scale*c)
            result = _compare(study=test,phases=32,correlated=True,linear_window=window)
            rows = [dict(row,weight=w) for row,w in zip(q["readings"],result["weights"])]
            if not g and a:
                print("weights",[(i,w) for i,w in enumerate(result["weights"]) if any(w)])
            out = interval(study=dict(test,readings=rows,correlated=True),counter=[0,1],irradiance_W_m2=1000)
            print(g,a,out["conditional_N"],flush=True)
            if not g and not a:
                lo,hi = out["conditional_N"]
                assert lo<=9.99028e-24<=hi


if __name__=="__main__":
    challenge()
