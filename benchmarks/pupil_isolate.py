"""One-variable controls on a shared pupil, #7 comment 8226842141."""
from decimal import Decimal
import numpy as np
from pupil_radiometry import (
    request, solve, quadrature, independent, generate, replay, line, compare,
)


def cases():
    rays, coeff = quadrature(), independent(16,5)
    assert np.max(abs(coeff-independent(8,3))) < 1e-10
    vector = np.array([1/14,5/28,.25,0,0,.25,5/28,1/14])
    for j,core in enumerate((vector,vector.reshape(4,2)[:,::-1].flatten())):
        f = (.0005,.002)[j]
        meter,held,guard = generate(rays,coeff,core,f,7741+j)
        truth = (1-f)*.95*replay(rays,core)[1]+f*line(690,8)
        powers = [round(float(x*(1-f)),14) for x in core]
        powers[-1] = float(Decimal(1)-Decimal(str(f))-sum(Decimal(str(x)) for x in powers[:-1]))
        reference = dict(source="characteristic matrices",kind="numerical",weights=powers+[f],
                         component_W=np.r_[coeff[:8],coeff[-1]].tolist(),survival=.95)
        yield j, dict(request(meter),segments=8,subtiles=[2,2]), (reference,truth,held,guard)


def check(result,ref):
    reference,truth,held,guard = ref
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
    budget = compare(result=result,**reference)
    for side,value in zip(("lower","upper"),(a,b)):
        steps = budget[side]["increments_W"]
        assert abs(truth+sum(steps.values())-value)<1e-12
    print(result["status"],ok,"mW",*[round(1000*y,6) for y in
          (a,b,b-a,*(budget[s]["increments_W"]["core_response"] for s in ("lower","upper")))],
          flush=True)


if __name__=="__main__":
    for j,case,ref in cases():
        aligned = dict(case["assessment"],shift_u=[0,0],shift_v=[0,0])
        controls = dict(base={},spatial=dict(subtiles=[4,2]),spectrum=dict(segments=16),
                        angle=dict(core_angle_panels=8),aligned=dict(assessment=aligned))
        for name,changes in controls.items():
            result = solve(**dict(case,**changes))
            if name=="base":
                recipe = result["recipe"]
                vertices = result["spectrum"]["fit_vertices"]
            assert recipe==result["recipe"] and vertices==result["spectrum"]["fit_vertices"]
            print(j,name,end=" ")
            check(result,ref)
