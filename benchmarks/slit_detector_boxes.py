"""Calibrated detector support on radius halves and index quadrants."""
from slit_detector_family import groups,linked,compare


if __name__=="__main__":
    for g,N,batch,case in groups():
        for mode in ("separate","shared"):
            for phases in (32,64):
                result = compare(**linked(case),annular_radius=.001,annular_gain=mode,
                                 refine=True,phases=phases)
                regions = result["refinement"]["regions"]
                print(g,N,mode,phases,result["status"],
                      *[min(r[k]["signed_lower"] for r in regions) for k in ("detectors","all")],
                      [i for i,r in enumerate(regions) if r["status"]!="excluded"])
                if mode=="separate" or not g or result["status"]=="excluded":
                    break
