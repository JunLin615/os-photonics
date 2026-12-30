"""Joint test of annular means, visible pixels and original cycle projection."""
import json
import sys
from slit_visible import inputs,groups,compare


def linked(case):
    args = inputs(case)
    keys = ("forward","backward","annuli_deg","ramps","legendre","annular_power","field_margin")
    args["annuli"] = []
    for scan,raw in zip(args["scans"],case["direct"]):
        scan["alpha"] /= 2
        args["annuli"].append(dict(alpha=scan["alpha"],**{k:raw[k] for k in keys}))
    return dict(args,gain_radius=.001)


if __name__=="__main__":
    for g,N,batch,case in groups():
        args = linked(case)
        for r in (0.,.0001,.001):
            if "--export" in sys.argv:
                print(json.dumps(dict(args,annular_radius=r)))
                sys.exit()
            result = compare(**args,annular_radius=r)
            print(g,N,r,result["status"],*[result["scores"][k]["signed_lower"]
                                           for k in ("annular","both","detectors","all")])
