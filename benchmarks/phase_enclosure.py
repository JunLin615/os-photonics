"""Check nonemptiness and shared reverse phase under the installed four readings."""
from decimal import Decimal, localcontext
import json
import subprocess
import sys

from flint import acb, arb, ctx
from os_photonics.conditional_force import upper
from os_photonics.conditional_force import require_uniform_slit
from os_photonics.radial_enclosure import enclose, slit


def compatible(q):
    # Frozen nominal compare candidate of benchmarks/slit_phase.py, challenge(0).
    s = q["study"]
    require_uniform_slit(s)
    radius = "142.08445018053038"
    index = ("1.5001382265279166", ".010026499672646544")
    gains = {"5": (".999375819732158", "-.0004222263495604391"),
             "16": (".9993758197321583", "-.0004222263495602418")}
    offset = "6.834150414886526e-15"
    if not (abs(Decimal(radius)-s["radius_nm"]) <= s["radius_error_nm"]
            and sum((Decimal(v)-t)**2 for v, t in zip(index, s["n"])) <= s["index_radius"]**2
            and abs(Decimal(offset)) <= s["offset_limit_deg"]
            and all((Decimal(a)-1)**2+Decimal(b)**2 <= s["gain_error"]**2
                    for a, b in gains.values())):
        raise ArithmeticError("candidate outside priors")
    models = {(0, sign): enclose(radius_nm=radius, core=index, edge=index,
                                 wavelength_nm=s["wavelength_nm"], counter=(0, sign),
                                 irradiance_W_m2=q["irradiance_W_m2"],
                                 order=10, steps=20, degree=64, bits=224)
              for sign in (1, -1)}
    errors = []
    for row in s["readings"]:
        pair = slit(models[tuple(row["counter"])], angles_deg=[row["angle_deg"]],
                    half_deg=str(s["slit_half_deg"]), offset_deg=offset, gain=gains[row["group"]])[0]
        predicted = pair[("S1", "S2").index(row["channel"])]
        observed = acb(*map(str, row["observed"]))
        errors.append(abs(predicted-observed))
    cost = max(v.upper() for v in errors)+arb(str(s["margin"]))
    f = models[tuple(q["counter"])]["force_N"]
    print("force N", f, "largest error + margin", cost)
    if not cost <= arb(str(s["error"])):
        raise ArithmeticError("candidate unresolved")
    return f


if __name__ == "__main__":
    raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics",
                                   "--python-example", "slit_direction"])
    q = json.loads(raw, parse_float=Decimal)
    with ctx.workprec(224), localcontext() as precision:
        precision.prec = 80
        f = compatible(q)
        for limit in ("0", ".001", ".01", ".1"):
            out = upper(**q, common_phase_deg=limit, multiplier_N="7.851853078648877e-19")
            print(limit, "upper N", out["upper_N"], "pass", out["upper_N"] < arb("-1e-28"))
            if not f < out["upper_N"]:
                raise ArithmeticError("bound conflicts with witness")
