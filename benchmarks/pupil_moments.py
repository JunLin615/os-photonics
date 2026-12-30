"""Hypothetical independent core moments, #7 comment 8226054874."""
from fractions import Fraction
from unittest.mock import patch
import numpy as np
from os_photonics.pupil_joint import solve,compare
from os_photonics.pupil_moments import coefficients
from pupil_boxes import checked
from pupil_transfer import generate,oracle,line,spectrum


def calibration():
    target = np.zeros(5)
    for wl,m,q,_,_ in spectrum(8):
        x = (wl-532)/24
        target += m*np.array([x,x*x,q,q*x,q*x*x])
    limits = [dict(component=c,order=k,interval=[float(x-.002),float(x+.002)])
              for c,k,x in zip("IIQQQ",[1,2,0,1,2],target)]
    return dict(source="hypothetical independent core moments",scale_nm=24,limits=limits)


def matrix(spec,prior):
    table = coefficients(offsets_nm=spec["offsets_nm"],mixture_axes=spec["mixture_axes"],**prior)
    numeric = np.zeros((5,8))
    for wl,m,q,i,t in spectrum(8):
        x = (wl-532)/24
        for j,h in ((i,1-t),(i+1,t)):
            w = m*h/((1-t)*[1.7,1.2,.8][i]+t*[1.2,.8,2.3][i])*(8 if j in (0,3) else 4)
            for k,s in enumerate((1,-1)):
                numeric[:,2*j+k] += w*np.array([x,x*x,s,s*x,s*x*x])
    assert np.max(abs(numeric-np.array(table)[:,:,0]))<1e-12
    return numeric


if __name__=="__main__":
    rng = np.random.default_rng(7491)
    generate(rng,.004,32)
    case,_,share,ratio = generate(rng,.014,-36)
    prior = calibration()
    values = matrix(case["spectrometer"],prior)
    truth = .986*oracle(16,5)+.014*line(690,8)
    assert abs(truth-(.986*oracle(8,3)+.014*line(690,4)))<1e-10
    for n in (2,5):
        rows = prior["limits"][:n]
        with patch("os_photonics.pupil_joint._masses",checked):
            result = solve(**case,moments=dict(prior,limits=rows))
        audit = result["spectrum"]
        print(n,truth,result["status"],result.get("residual_W"),audit.get("holdout"),audit["vertices_per_box"],flush=True)
        for v in audit["fit_vertices"]+[audit["joint_weights"]]:
            core = np.array([float(Fraction(x)) for x in v[:8]])
            for row,m in zip(rows,values@core/core.sum()):
                a,b = row["interval"]
                assert a-1e-12<=m<=b+1e-12
        assert result["residual_W"][0]<=truth<=result["residual_W"][1]
        ok = result["status"]=="above"
        for row,key,p,width in zip(audit["holdout"],("ratio","share"),(ratio,share),(.003,.05)):
            a,b = row[key]
            assert a<=p<=b
            ok &= b-a<=width
        print("Pass",ok,flush=True)
    first = prior["limits"][0]
    first["interval"] = [x+.30 for x in first["interval"]]
    control = compare(**{k:case[k] for k in ("spectrometer","guard","alignment","visibility",
                     "calibration_grid","guard_risk","same_distribution")},main_risk=.02,moments=prior)
    print("Shifted",control["status"])
    assert control["status"]=="fit_mismatch"
