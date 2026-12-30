"""Challenge installed local strip allocations with translated returns. #7 8236141855."""
from fractions import Fraction as F
import json
from os_photonics import session
from os_photonics.plate_report import solve
from os_photonics.strip_return import propagate
from os_photonics.utilities import guide


def responses(run, case, depth, panels):
    rows = []
    for line in case["lines"]:
        layers = [dict(n=n, thickness_nm=d) for n,d in zip(line["indices"],case["nominal_nm"])]
        pair = []
        for center in case["centers_mm"]:
            r = propagate(source=case["source"], layers=layers, run=run,
                          substrate_n=line["substrate_n"], thickness_nm=depth,
                          wavelength_nm=line["wavelength_nm"], angle_deg=line["angle_deg"],
                          polarization=line["polarization"], edge_nm=[v*1e6 for v in case["x_mm"]],
                          center_nm=center*1e6, waist_nm=case["radius_mm"]*1e6,
                          slope_per_mm=.01, panels=panels)
            assert abs(r["balance_error"]) < 1e-10
            pair.append({k:r[k] for k in ("T","side","missed","R","balance_error")})
        rows.append(pair)
    return rows


def evaluate(lines, pairs, left):
    ports = [{k:f*a[k]+(1-f)*b[k] for k in a} for (a,b),f in zip(pairs,left)]
    weights = [r["T"]*line["wavelength_nm"]*line["qe"]*float(F(line["power_W"]))
               for r,line in zip(ports,lines)]
    return dict(ports=ports, share=weights[0]/sum(weights),
                signal_T=sum(row["T"] for row in ports[1:])/2)


def study():
    case = guide("plate_report")["example"]
    safe = list(map(float,map(F,solve(**case)["safe"]["left"])))
    with session() as run:
        for h in [*range(499500,500501,100),499665.52734375]:
            a,b = (responses(run,case,h,p) for p in (2,4))
            for name,left in (("original",[1,.5,0]),("minimax",[0,.5,1]),("safe_node",safe)):
                coarse,fine = (evaluate(case["lines"],r,left) for r in (a,b))
                if name == "original" and h in (500000,500100):
                    expected = .10111176485 if h == 500000 else .10520009281
                    assert abs(fine["share"]-expected) <= 1e-8
                delta = abs(fine["share"]-coarse["share"])
                yield dict(depth_nm=h, name=name, left=left, coarse=coarse, fine=fine,
                           change=delta, stable=delta <= 1e-6, within=fine["share"] <= .08)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False))
