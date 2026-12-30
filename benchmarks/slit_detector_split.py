"""Zoom into surviving high-scale cells of the common readout comparison."""
from cmath import exp
from math import pi,ulp
from slit_detector_family import groups,linked,compare
from os_photonics.slit_visible import _children,_planes,_annular,_local,_bound,batch


def quarter(study,i):
    # Cover the parent index *square*, not its enclosing disk.
    child = _children(study)[i]
    width = study["index_radius"]/2+4*sum(map(ulp,child["n"]))
    return _children(dict(study,n=child["n"],radius_nm=child["radius_nm"],
                          radius_error_nm=child["coefficient_range"]["radius_error_nm"],
                          index_radius=width))


def scores(args,result,cases,phases=32,mode="shared",shared_edges=False):
    study = args["family"]["slit"]["receiver"]["study"]
    plane = result["family"]["slit"]["receiver"]["projection_plane"]
    directions = [exp(2j*pi*k/phases) for k in range(phases)]
    for case,item in zip(cases,batch(cases),strict=True):
        report = item["result"]["standing"]["coefficient_range"]
        assert report["status"]=="bounded"
        rows = []
        for s,ring in zip(result["scans"],args["annuli"],strict=True):
            for j in (0,1):
                rows.extend(_planes(s,report,j,directions,.001,args["error"]))
            extra,_ = _annular(s,report,directions,.001,args["error"],mode,shared_edges=shared_edges,**ring)
            rows.extend(extra)
        yield (_bound(rows,phases)["signed_lower"],
               _bound(rows+[_local(study,case,plane)],phases)["signed_lower"])


if __name__=="__main__":
    for g,N,_,case in groups():
        if N!=10**14:
            continue
        args = linked(case)
        study = args["family"]["slit"]["receiver"]["study"]
        res = compare(**args,annular_radius=.001,annular_gain="shared",refine=True)
        remaining = [i for i,v in enumerate(res["refinement"]["regions"])
                     if v["status"]!="excluded"]
        assert remaining==([5,7] if g else list(range(8)))
        for i in remaining:
            cells = quarter(study,i)
            if not g:
                cells = [c for c in cells if
                         abs(142.08-c["radius_nm"])<=c["coefficient_range"]["radius_error_nm"]
                         and abs(1.5+.01j-complex(*c["n"]))<=c["coefficient_range"]["index_radius"]]
            if cells:
                print(g,i,list(scores(args,res,cells)),flush=True)
