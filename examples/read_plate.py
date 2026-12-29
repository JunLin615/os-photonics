"""Read an enclosed power/2 coating table without Node or os_photonics."""
from bisect import bisect_left
from math import isfinite
import json
import sys


def read(table):
    if (table.get("schema") != "os-photonics/power/2" or table["kind"] != "calculated"
            or not table["source"].strip() or not table["adaptive"].get("enclose")
            or table["device"]["task"] not in ("backside", "film")):
        raise ValueError("expected an enclosed calculated coating table")
    channels = {}
    for r in table["rows"]:
        angle, p = r["angle_deg"], r["polarization"]
        w, t = r["wavelength_nm"], r["T"]
        if not (isfinite(angle) and abs(angle) < 90 and p in ("s", "p")
                and isfinite(w) and w > 0 and 0 <= t <= 1+1e-12):
            raise ValueError("invalid row")
        grid, values = channels.setdefault((angle, p), ([], []))
        if grid and grid[-1] >= w:
            raise ValueError("unordered channel")
        grid.append(w)
        values.append(r)

    def lookup(angle, polarization, wavelength_nm):
        key = (angle, polarization)
        if key not in channels or not isfinite(wavelength_nm):
            return None
        grid, rows = channels[key]
        i = bisect_left(grid, wavelength_nm)
        if i < len(grid) and grid[i] == wavelength_nm:
            return rows[i]["T"], 0
        if not i or i == len(grid):
            return None
        left = rows[i-1]
        test = left.get("sampling", {})
        bound = test.get("enclosure", {}).get("error_bound")
        if (test.get("status") != "sampled" or bound is None or not isfinite(bound)
                or not 0 <= bound <= table["adaptive"]["atol"]):
            return None
        f = (wavelength_nm-grid[i-1])/(grid[i]-grid[i-1])
        return left["T"]*(1-f)+rows[i]["T"]*f, bound

    return lookup


def instrument(table, rays):
    lookup = read(table)
    incident = known = error = missing = 0
    for r in rays:
        p = r["power_W"]
        if not isfinite(p) or p <= 0:
            raise ValueError("expected positive incident watts")
        incident += p
        found = lookup(r["angle_deg"], r["polarization"], r["wavelength_nm"])
        if found is None:
            missing += p
        else:
            t, bound = found
            known += p*t
            error += p*bound
    return dict(incident_W=incident, covered_T_W=known, uncovered_W=missing,
                transmitted_range_W=[max(0, known-error), min(incident, known+error+missing)])


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf-8") as stream:
        model = json.load(stream)
    print(json.dumps(instrument(model, json.load(sys.stdin)), allow_nan=False))
