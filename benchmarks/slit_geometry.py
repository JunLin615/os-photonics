"""Offset nominal annuli while retaining all synthetic counts and true edges."""
from slit_common import groups
from os_photonics.slit_common import compare


def study():
    for g,N,batch,case in groups():
        for delta in (.001,.01):
            limits = [[4+s*.8*delta,10+s*delta] for s in (1,-1)]
            for budget in (0,delta):
                scans = [dict(raw,annuli_deg=limits,annular_edge_deg=[[budget,budget]]*2)
                         for raw in case["direct"]]
                out = compare(**dict(case,direct=scans))
                coverage = []
                for (i,ready,x,f,_),raw in zip(batch,out["direct"]):
                    if raw["status"]!="bounded":
                        coverage.append((False,False,False))
                        print("unresolved",g,N,delta,budget,i,raw["force"].get("reason"))
                        continue
                    report = raw["force"]
                    poles = report["point_disks"]
                    ok = all(abs(complex(*poles[k]["center"])-v)<=poles[k]["radius"]
                             for k,v in zip(("forward","backward"),x))
                    a,b = report["conditional_N"]
                    coverage.append((ready and ok,a<=f<=b,a>0 or b<0))
                print(g,N,delta,budget,*map(sum,zip(*coverage)),out.get("with_projection",{}).get("signed_lower"))


if __name__=="__main__":
    study()
