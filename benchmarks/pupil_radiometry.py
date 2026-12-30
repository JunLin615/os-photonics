"""Moment count transfer into an angular film, #7 comment 8226619654."""
from decimal import Decimal
import json
import sys
import numpy as np
from os_photonics.pupil_attribution import compare
from os_photonics.pupil_radiometry import solve
from pupil_meter_lines import generate,quadrature,references,independent,replay,line
from pupil_wings import inputs


def request(meter):
    del meter["response_W"],meter["outside"]["lines"]["red"]["response_W"]
    return dict(meter=meter,calibration=references(),pilot_risk=.02,
                **{k:inputs[k] for k in ("design","assessment","observation","common_geometry")})


if __name__=="__main__":
    rays,coeff = quadrature(),independent(16,5)
    assert np.max(abs(coeff-independent(8,3)))<1e-10
    vector = np.array([1/14,5/28,.25,0,0,.25,5/28,1/14])
    for j,core in enumerate((vector,vector.reshape(4,2)[:,::-1].flatten())):
        f = (.0005,.002)[j]
        meter,held,guard = generate(rays,coeff,core,f,7741+j)
        case = request(meter)
        truth = (1-f)*.95*replay(rays,core)[1]+f*line(690,8)
        for n in (1,2):
            case.update(segments=4*n,subtiles=[n,n])
            if "--export" in sys.argv:
                print(json.dumps(case))
                raise SystemExit
            result = solve(**case)
            audit = result["spectrum"]
            a,b = result["residual_W"]
            assert a<=truth<=b and audit["witness"]
            ok = b-a<1e-4 and result["status"]==("above" if truth>0 else "below")
            for rows,key,p,budget in ((audit["holdout"],"share",held,.01),
                                      (audit["guard_holdout"],"ratio",guard,.003),
                                      (audit["calibration"]["holdout"],"ratio",.8*(1+.012*.5-.025*.25),.01)):
                u,v = rows[0][key]
                assert u<=p<=v
                ok &= v-u<=budget
            powers = [round(float(x*(1-f)),14) for x in core]
            powers[-1] = float(Decimal(1)-Decimal(str(f))-sum(Decimal(str(x)) for x in powers[:-1]))
            budget = compare(result=result,source="characteristic matrices",kind="numerical",weights=powers+[f],
                             component_W=np.r_[coeff[:8],coeff[-1]].tolist(),survival=.95)
            print(j,n,truth,result["status"],[a,b],len(audit["fit_vertices"]),ok,flush=True)
            for side,value in zip(("lower","upper"),(a,b)):
                steps = budget[side]["increments_W"]
                assert abs(truth+sum(steps.values())-value)<1e-12
                print(side,steps,flush=True)
