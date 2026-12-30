"""Independent decimal-input checks of the installed synthetic #1061 witness."""
from decimal import Decimal, localcontext
import json
import subprocess
import sys

from flint import arb, acb, ctx
from os_photonics.conditional_force import require_uniform_slit
from os_photonics.radial_enclosure import enclose, slit


def disk(value, center, radius):
    if sum((a-b)**2 for a, b in zip(value, center)) > radius**2:
        raise ArithmeticError("outside disk")


def audit(q, radius_error=Decimal(0), panels=1):
    study, candidate = q["study"], q["candidate"]
    require_uniform_slit(study)
    layers = q["layers"]
    groups = candidate["groups"]
    rows = study["readings"]
    if not (len(rows) == 44 and len(groups) == 22 and set(groups) == {r["group"] for r in rows}
            and study["gain_links"] is None and study["offset_links"] is None
            and len(layers) == 2 and layers[0]["n"] == layers[1]["n"]
            and layers[1]["outer_nm"] == 2*layers[0]["outer_nm"] == study["radius_nm"]
            and q["counter"] == [0, 1] and study["wavelength_nm"] == 532):
        raise ValueError("expected the fixed half-core witness with 22 free groups")
    if abs(candidate["radius_nm"]-study["radius_nm"])+radius_error > study["radius_error_nm"]:
        raise ArithmeticError("radius outside prior")
    disk(candidate["n"], study["n"], study["index_radius"])
    for group in groups.values():
        disk(group["gain"], (1, 0), study["gain_error"])
        if abs(group["offset_deg"]) > study["offset_limit_deg"]:
            raise ArithmeticError("offset outside prior")
    for uniform in (False, True):
        radius = candidate["radius_nm"] if uniform else study["radius_nm"]
        core = candidate["n"] if uniform else layers[0]["n"]
        edge = core if uniform else layers[1]["outer_n"]
        width = radius_error/panels
        results = []
        for i in range(panels):
            center = radius+(2*i+1-panels)*width
            fields = {}
            for s in (1, -1):
                fields[0, s] = enclose(radius_nm=str(center), radius_error_nm=str(width),
                                       wavelength_nm=study["wavelength_nm"],
                                       irradiance_W_m2=q["irradiance_W_m2"], counter=(0, s),
                                       core=tuple(map(str, core)), edge=tuple(map(str, edge)),
                                       order=10, steps=20, degree=64, bits=224)
            residuals = []
            for row in rows:
                gain, offset = (1, 0), 0
                if uniform:
                    group = groups[row["group"]]
                    gain, offset = tuple(map(str, group["gain"])), str(group["offset_deg"])
                pair = slit(fields[tuple(row["counter"])], angles_deg=[row["angle_deg"]],
                            half_deg=str(study["slit_half_deg"]), gain=gain, offset_deg=offset)[0]
                observed = acb(*map(str, row["observed"]))
                residuals.append(abs(pair[("S1", "S2").index(row["channel"])]-observed))
            amplitude = max(v.upper() for v in residuals)+arb(str(study["margin"]))
            force = fields[tuple(q["counter"])]["force_N"]
            margin = arb(str(q["force_margin_N"]))
            delta = abs(force-arb(str(q["force_N"])))+margin
            results.append((amplitude, force, delta))
        amplitude = max(a.upper() for a, _, _ in results)
        delta = max(d.upper() for _, _, d in results)
        for _, f, _ in results:
            force = force.union(f)
        print("uniform", uniform, "force endpoints", force.lower(), force.upper(),
              "force residual + margin", delta,
              "largest amplitude residual + margin", amplitude)
        if not (amplitude <= arb(str(study["error"])) and delta <= arb(str(q["force_error_N"]))
                and (force > margin if uniform else force < -margin)):
            raise ArithmeticError("unresolved force witness")


if __name__ == "__main__":
    raw = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics",
                                   "--python-example", "slit_force"])
    with localcontext() as precision, ctx.workprec(224):
        precision.prec = 80
        case = json.loads(raw, parse_float=Decimal)
        if sys.argv[1:] == ["--radius"]:
            audit(case, Decimal(".0001"), 32)
        else:
            audit(case)
