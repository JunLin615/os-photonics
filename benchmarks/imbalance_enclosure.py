"""Replay opposite-sign proposals and uniform family bounds under imbalance."""
from decimal import Decimal, localcontext
import json
import subprocess
import sys

from flint import acb, arb, ctx
from os_photonics.conditional_force import upper
from os_photonics.conditional_force import require_uniform_slit
from os_photonics.radial_enclosure import enclose, slit


def proposal(q, a, radius, n, offset, gains):
    s = q["study"]
    require_uniform_slit(s)
    if not (abs(Decimal(radius)-s["radius_nm"]) <= s["radius_error_nm"]
            and sum((Decimal(v)-t)**2 for v, t in zip(n, s["n"])) <= s["index_radius"]**2
            and abs(Decimal(offset)) <= s["offset_limit_deg"]
            and all((Decimal(g)-1)**2+Decimal(h)**2 <= s["gain_error"]**2
                    for g, h in gains.values())):
        raise ArithmeticError("outside priors")
    ratio = 1+Decimal(a)
    fields = {(0, sign): enclose(radius_nm=radius, core=n, edge=n, wavelength_nm=s["wavelength_nm"],
                                 irradiance_W_m2=q["irradiance_W_m2"], counter=(0, str(sign*ratio)),
                                 order=10, steps=20, degree=64, bits=224)
              for sign in (1, -1)}
    residuals = []
    for row in s["readings"]:
        values = slit(fields[tuple(row["counter"])], angles_deg=[row["angle_deg"]],
                      half_deg=str(s["slit_half_deg"]), offset_deg=offset, gain=gains[row["group"]])[0]
        y = acb(*map(str, row["observed"]))
        residuals.append(abs(values[("S1", "S2").index(row["channel"])]-y))
    force = fields[tuple(q["counter"])]["force_N"]
    lo = max(v.lower() for v in residuals)
    hi = max(v.upper() for v in residuals)
    print(a, "force N", force, "max residual", lo.union(hi),
          "positive witness", force > arb("1e-28") and hi+arb(str(s["margin"])) <= arb(str(s["error"])))


if __name__ == "__main__":
    raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics",
                                   "--python-example", "slit_direction"])
    q = json.loads(raw, parse_float=Decimal)
    with ctx.workprec(224), localcontext() as precision:
        precision.prec = 80
        proposal(q, "-.0001", "142.07581701625588", ("1.5001380822472075", ".010027225020754649"),
                 ".0011310031410780082", {"5": (".999565733759081", "-.0003000464732826374"),
                                         "16": (".9995702235026767", "-.0003322184735098906")})
        proposal(q, "-.001", "142.09999999998", ("1.5000043055227115", ".009993575782959691"),
                 ".0157275851678734", {"5": (".9999225005402794", "-.00017088731591466763"),
                                       "16": (".9999900555171929", "-.0005252978240071265")})
        for A in ("1e-5", "1e-4", "1e-3"):
            for phase in (0, ".01"):
                out = upper(**q, common_phase_deg=phase, common_amplitude_error=A,
                            multiplier_N="7.851853078648877e-19")
                print(A, phase, out["upper_N"], out["upper_N"] < arb("-1e-28"))
