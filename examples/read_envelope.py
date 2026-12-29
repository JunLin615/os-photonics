"""Independent standard-library reader for a fixed source and detector."""
import json
import math
import sys


def instrument(model, request):
    if model["schema"] != "os-photonics/receiver-envelope/1":
        raise ValueError("unknown envelope")
    a, b = request["scale_range"]
    if not 0 < a <= b < math.inf:
        raise ValueError("invalid common scale range")
    if request["signal_profile"] != model["signal_profile"]:
        raise ValueError("use the specified source shape and detector only")
    # Unknown angular or polarization channels retain the full passive range.
    def lookup(row, kind):
        angle = row["angle_deg"]
        if not math.isfinite(angle) or not -90 < angle < 90:
            raise ValueError("invalid incidence")
        if kind == "pump":
            if not model["pump_nm"][0] <= row["wavelength_nm"] <= model["pump_nm"][1]:
                return None
        pol = row["polarization"]
        if pol not in ("p", "s", "unknown"):
            raise ValueError("invalid local polarization")
        lo, hi = model[kind+"_scale"]
        if not lo <= a <= b <= hi:
            return None
        options = []
        for p in (("s", "p") if pol == "unknown" else (pol,)):
            rows = [r for r in model[kind] if r["polarization"] == p and
                    r["angles"][0] <= angle <= r["angles"][1]]
            if not rows:
                return None
            lower = max(r["T"][0] for r in rows)
            upper = min(r["T"][1] for r in rows)
            if not 0 <= lower <= upper <= 1:
                raise ValueError("inconsistent response")
            options.append((lower, upper))
        return min(r[0] for r in options), max(r[1] for r in options)

    report = {}
    for kind in ("pump", "signal"):
        low = high = total = missing = 0.
        for r in request[kind]:
            power = r["power_W"]
            if not math.isfinite(power) or power <= 0:
                raise ValueError("expected positive watts")
            interval = lookup(r, kind)
            if interval is None:
                missing += power
                interval = (0, 1)
            total += power
            low += interval[0]*power
            high += interval[1]*power
        if not 0 < total < math.inf:
            raise ValueError("supply both bands")
        report[kind] = dict(incident_W=total, uncovered_W=missing, fraction=[low/total, high/total])
        if kind == "pump":
            report[kind]["leak_W"] = [low, high]
        else:
            report[kind]["detected_e_s"] = [x*model["unfiltered_e_s_per_W"] for x in (low, high)]
    return report


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as f:
        print(json.dumps(instrument(json.load(f), json.load(sys.stdin)), allow_nan=False))
