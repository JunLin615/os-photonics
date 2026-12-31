"""Export a front-incident isotropic stack as native OS Optics power tables."""
from copy import deepcopy
from decimal import Decimal, localcontext
import json
import math
import re
import sys

from . import session

_NAMES = ("reflectance_s", "reflectance_p", "transmittance_s", "transmittance_p")
_KINDS = ("ANTI_REFLECTION", "UNCOATED", "DIELECTRIC_HIGH_REFLECTOR", "METALLIC_REFLECTOR",
          "BEAMSPLITTER", "DICHROIC", "BANDPASS", "EDGEPASS", "NOTCH", "NEUTRAL_DENSITY")


def _number(x):
    return type(x) in (int, float) and math.isfinite(x)


def _grid(values):
    if (not isinstance(values, list) or len(values) < 2 or not all(map(_number, values))
            or any(a >= b for a, b in zip(values, values[1:]))):
        raise ValueError("expected a strictly increasing list of at least two numbers")
    fine = [values[0]]
    for a, b in zip(values, values[1:]):
        mid = (a + b) / 2
        if not a < mid < b:
            raise ValueError("no representable midpoint")
        fine.extend([mid, b])
    return fine


def _passive(r, t):
    # PublicCoatingV1 checks exact decimal sums, even for floating point data.
    if min(r, t) < 0 or r+t > 1+1e-12:
        raise ValueError("non-passive film result")
    with localcontext() as ctx:
        ctx.prec = 400
        if Decimal(str(r)) + Decimal(str(t)) > 1:
            # Keep weak channels. Round the larger toward zero if necessary.
            large, small = max(r, t), min(r, t)
            large = float(1-Decimal(str(small)))
            if Decimal(str(large)) + Decimal(str(small)) > 1:
                large = math.nextafter(large, 0)
            return (large, small) if r >= t else (small, large)
    return r, t


def solve(*, source, coating_id, kind, stack, wavelength_nm, aoi_deg, power_atol):
    """Return a JSON report. Release both native tables only on sampled agreement."""
    if (not isinstance(source, str) or not source.strip() or not isinstance(coating_id, str)
            or not re.fullmatch("[A-Z0-9][A-Z0-9_.-]{0,95}", coating_id) or kind not in _KINDS):
        raise ValueError("expected source, uppercase coating_id and an OS Optics coating kind")
    if (not isinstance(stack, dict) or set(stack)-{"incident_n", "layers", "substrate_n"}
            or not {"layers", "substrate_n"} <= set(stack)):
        raise ValueError("expected layers, substrate_n and optional incident_n")
    if (not isinstance(stack["layers"], list) or any(
            not isinstance(layer, dict) or set(layer) != {"n", "thickness_nm"}
            for layer in stack["layers"])):
        raise ValueError("supply only n and thickness_nm for each layer")
    if not _number(power_atol) or power_atol < 0:
        raise ValueError("power_atol must be finite and nonnegative")
    waves, angles = _grid(wavelength_nm), _grid(aoi_deg)
    if (waves[0] <= 0 or angles[0] < 0 or angles[-1] >= 90
            or len(wavelength_nm)*len(aoi_deg) > 65536):
        raise ValueError("positive wavelengths, AOI in [0,90), at most 65536 nodes")
    raw = {}
    balance = 0.
    with session() as run:
        for i, w in enumerate(waves):
            for j, a in enumerate(angles):
                s, p = [row["result"] for row in run([
                    dict(stack, task="film", wavelength_nm=w, angle_deg=a, polarization=pol)
                    for pol in ("s", "p")])]
                raw[i, j] = s["R"], p["R"], s["T"], p["T"]
                balance = max(balance, abs(s["balance_error"]), abs(p["balance_error"]))

    table = dict(wavelength_nm=list(wavelength_nm), aoi_deg=list(aoi_deg))
    nodes = {}
    for i in range(0, len(waves), 2):
        for j in range(0, len(angles), 2):
            rs, rp, ts, tp = raw[i, j]
            rs, ts = _passive(rs, ts)
            rp, tp = _passive(rp, tp)
            nodes[i, j] = rs, rp, ts, tp
    for k, name in enumerate(_NAMES):
        table[name] = [[nodes[i, j][k] for j in range(0, len(angles), 2)]
                       for i in range(0, len(waves), 2)]
    worst = {}
    for (i, j), values in raw.items():
        corners = [nodes[x, y] for x in (i-i%2, i+i%2) for y in (j-j%2, j+j%2)]
        for k, name in enumerate(_NAMES):
            predicted = math.fsum(c[k] for c in corners)/4
            error = abs(predicted-values[k])
            if name not in worst or error > worst[name]["error"]:
                worst[name] = dict(error=error, wavelength_nm=waves[i], aoi_deg=angles[j],
                                   film=values[k], table=predicted)
    peak = max(v["error"] for v in worst.values())
    ok = peak <= power_atol
    project = dict(coating_id=coating_id, display_name=coating_id, kind=kind,
                   angular_spectrum=dict(table, status="DECLARED"), aoi_reference="INCIDENT_MEDIUM",
                   valid_aoi_deg=dict(min_deg=angles[0], max_deg=angles[-1], status="DECLARED"),
                   basis=f"OS Photonics film. Simulated front incidence only. Power only. "
                         f"Maximum sampled absolute difference {peak}. Retain companion report.")
    return dict(status="sampled_pass" if ok else "unresolved", source=source,
                request=dict(coating_id=coating_id, kind=kind, stack=deepcopy(stack),
                             wavelength_nm=list(wavelength_nm), aoi_deg=list(aoi_deg), power_atol=power_atol),
                worst=worst, sampled_points=len(raw), max_abs_balance=balance,
                project_coating=project if ok else None,
                engine_coating=dict(table, kind="tabulated") if ok else None)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
