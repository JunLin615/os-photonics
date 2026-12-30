"""Transfer calibrated finite tails, #7 comment 8227059299."""
from decimal import Decimal
import json
import sys
from pupil_band import cases
from pupil_isolate import check, solve, request, compare


if __name__=="__main__":
    for j,rays,meter,control,(truth,held,guard,f) in cases():
        responses = meter["response_W"]+[meter["outside"]["lines"]["red"]["response_W"]]
        vector = [1/14,5/28,.25,0,0,.25,5/28,1/14]
        w = [round(vector[i^j]*(1-f),14) for i in range(8)]
        w[-1] = float(Decimal(1)-Decimal(str(f))-sum(Decimal(str(x)) for x in w[:-1]))
        # Supplied responses include 95% survival. Undo it before attribution.
        ref = dict(source="characteristic matrices",kind="numerical",weights=w+[f],
                   component_W=[x/.95 for x in responses],survival=.95)
        case = dict(request(meter),core_order=2,subtiles=[2,2],segments=8)
        for n in (None,4,16):
            if "--export" in sys.argv:
                print(json.dumps(dict(case,outside_segments=16)))
                raise SystemExit
            result = solve(**case,outside_segments=n)
            if n is None:
                baseline = result
            assert result["spectrum"]==baseline["spectrum"]
            assert result["recipe"]==baseline["recipe"]
            print(j,n,end=" ")
            check(result,(ref,truth,held,guard))
            report = compare(result=result,**ref)
            print("outside mW",*[1000*report[s]["increments_W"]["outside_response"]
                                 for s in ("lower","upper")],flush=True)
