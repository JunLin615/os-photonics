"""Shared center in photon observations and film, #7 comment 8225227393."""
import json
import sys
import numpy as np
from os_photonics.pupil_center import solve
from pupil_transfer import generate,oracle,line,offsets


def detector(row):
    # Source hat breakpoints shift. Detector knot wavelengths remain fixed.
    grid = [506,508,524,540,556,558]
    for port in "TC":
        eff = row.pop("efficiency_"+port)
        row[port+"_curve"] = [[wl,*pair] for wl,pair in zip(grid,[eff[0],*eff,eff[-1]])]
    raw = np.array(offsets)+532
    knots = raw+.375
    heights = [1.7,1.2,.8,2.3]
    x,w = np.polynomial.legendre.leggauss(8)
    cuts = sorted(set(knots)|{v for v in raw if knots[0]<v<knots[-1]})
    for a,b in zip(cuts,cuts[1:]):
        for z,r in zip(x,w):
            wl = a+(b-a)*(z+1)/2
            density = np.interp(wl,knots,heights)
            q = np.interp(wl,knots,[-1.7,1.2,.8,-2.3])/density
            j = max(0,min(2,int(np.searchsorted(raw,wl)-1)))
            y = max(0,min(1,(wl-raw[j])/16))
            yield wl,density*r*(b-a)/128,q,j,y


if __name__=="__main__":
    case,_,share,ratio = generate(np.random.default_rng(7527),.004,32,detector)
    spec = case["spectrometer"]
    del spec["photon_anchor_nm"]
    spec["source_interval_nm"] = [531.5,532.5]
    case.update(calibration_grid=[1,1])
    if "--export" in sys.argv:
        print(json.dumps(dict(case,center_panels=4)))
        raise SystemExit
    truth = .996*oracle(16,5,.375)+.004*line(690,8)
    assert abs(truth-(.996*oracle(8,3,.375)+.004*line(690,4)))<=1e-10
    print(truth,share,ratio,flush=True)
    for n in (1,4):
        result = solve(**case,center_panels=n)
        print(n,result["status"],result.get("residual_W"),result.get("holdout"),flush=True)
        print([(x["center_nm"],x["status"],x["fit_vertices"]) for x in result["panels"]],flush=True)
        assert any(a<=532.375<=b for a,b in result["fit_intervals_nm"])
        a,b = result["residual_W"]
        assert a<=truth<=b
        ok = result["status"]==("below" if truth<0 else "above")
        for row,key,x,width in zip(result["holdout"],("ratio","share"),(ratio,share),(.003,.05)):
            a,b = row[key]
            assert a<=x<=b
            ok &= b-a<=width
        print("Pass",ok,flush=True)
    spec["source_interval_nm"] = [532,532]
    result = solve(**case)
    print("Fixed center",result["status"],result.get("residual_W"),flush=True)
