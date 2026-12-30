"""Transfer independent line peak bounds to broad standards. #7 comment 8230560349."""
from fractions import Fraction as F
import json
from pathlib import Path

from pupil_channel_spectrum import capture, cases, solve, calibrate, read
from pupil_channel_smooth import samples, solve as lines, design
from os_photonics.pupil_gauge import _bernstein


def check_curvature(plan):
    # d = -.002 (1-q²) sin²(512 pi x), |q|<=1.
    for row in plan["coefficients"]:
        q = list(map(F,row))
        first = [k*c for k,c in enumerate(q) if k]
        second = [k*c for k,c in enumerate(first) if k]
        a,b = (max(map(abs,_bernstein(poly,64))) for poly in (first,second))
        w = 512*F(22,7)
        assert (2*(a*a+b)+4*a*w+2*w*w)/500<20000


def main():
    # Freeze the same optical model as #1425. Regenerate via pupil_channel_tilt.py --paired.
    path = Path(__file__).resolve().parents[1]/"os_photonics"/"pupil_channel_pair_example.json"
    model = json.loads(path.read_text())["calibration"]["model"]
    plan = design(**model)
    check_curvature(plan)
    bounds = {}
    for truth,shift,tilt,budget,base,science in cases(model):
        if abs(tilt)!=.05:
            continue
        slope = solve(**capture(tilt,budget))["slope"]
        options = [("assumed",None,None,.002),("passive",None,None,2)]
        for n in (16,128):
            for M in ((1.25,20000) if truth else (1.25,)):
                key = n,M,budget
                if key not in bounds:
                    template = dict(base,source="independent point standards",curvature=M)
                    del template["matched_hats"],template["peak_error"]
                    # Both responses have exactly these point values including the held line.
                    data = samples(template,plan,n,0,budget/(2*n+5))
                    assert all((512*r["x"]).is_integer() for r in data["frames"] if r["x"] is not None)
                    bounds[key] = lines(**data)
                result = bounds[key]
                options.append((result["status"],n,M,result.get("peak_error")))
        cache = {}
        for method,n,M,peak in options:
            row = dict(comb=truth,tilt=tilt,budget=budget,method=method,n=n,M=M,peak=peak,
                       supported=not (truth and M==1.25))
            if peak is not None:
                if peak not in cache:
                    cache[peak] = calibrate(**dict(base,slope=slope,shared_slope=True,
                                                   peak_error=peak,panels=256))
                fit = cache[peak]
                row.update(status=fit["status"])
                if fit["status"]=="outer_only":
                    error = fit["contrast_error"]
                    lo,hi = read(**science,contrast_error=error)["power_W"]
                    a,b = model["nominal_W"]
                    row.update(error=error,power_W=[lo,hi],passes=lo>0 and hi-lo<1e-4,
                               covers=lo<=a and b<=hi,encloses=error[0]<=truth*shift<=error[1])
            print(json.dumps(row),flush=True)


if __name__=="__main__":
    main()
