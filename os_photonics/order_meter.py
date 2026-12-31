"""Standalone standard-library reader for trusted order-bank/1 files."""
import json
import math
import sys


def _number(x):
    if type(x) not in (float,int) or not math.isfinite(x):
        raise ValueError("expected finite real")
    return x


def condition(wavelength_nm, angle_deg, azimuth_deg=0):
    if _number(wavelength_nm)<=0 or abs(_number(angle_deg))>=90:
        raise ValueError("invalid incidence")
    return wavelength_nm, angle_deg, _number(azimuth_deg)


def _unit(v, n):
    if len(v)!=n or abs(sum(abs(x)**2 for x in v)-1)>1e-10:
        raise ValueError("unit vector required")
    return v


def _pair(pair):
    a,b = pair
    return complex(_number(a),_number(b))


def _line(table, *, power_W, jones, **node):
    if _number(power_W)<0:
        raise ValueError("negative power")
    vector = _unit([_pair(v) for v in jones],2)
    key = condition(**node)
    row = table.get(key)
    if not row or row["status"]!="within_tolerance":
        return dict(status="missing" if not row else "unresolved", power_W=power_W)
    orders = []
    for o in row["orders"]:
        y = [sum(_pair(a)*b for a,b in zip(r,vector)) for r in o["jones"]]
        orders.append(dict(m=o["m"],n=o["n"],side=o["side"],direction=o["direction"],
                           power_W=power_W*sum(abs(v)**2 for v in y),
                           field_sqrt_W=[[v.real*math.sqrt(power_W),v.imag*math.sqrt(power_W)] for v in y]))
    return dict(status="covered",power_W=power_W,orders=orders)


def read(bank, *, lines, axis, half_angle_deg):
    if bank["schema"]!="os-photonics/order-bank/1" or not lines:
        raise ValueError("order-bank/1 and nonempty lines required")
    axis = _unit([_number(x) for x in axis],3)
    if not 0<=_number(half_angle_deg)<=180:
        raise ValueError("invalid half angle")
    threshold = math.cos(math.radians(half_angle_deg))
    table = {}
    for row in bank["nodes"]:
        node = row["input"]
        key = condition(node["wavelength_nm"],node["angle_deg"],node.get("azimuth_deg",0))
        if key in table:
            raise ValueError("duplicate illumination")
        table[key] = row
    results = [_line(table,**line) for line in lines]
    sums = dict(covered_W=0.,missing_W=0.,unresolved_W=0.,R_W=0.,T_W=0.,collected_W=0.)
    for result in results:
        sums[result["status"]+"_W"] += result["power_W"]
        for o in result.get("orders",[]):
            sums[o["side"]+"_W"] += o["power_W"]
            o["accepted"] = sum(a*b for a,b in zip(axis,o["direction"])) >= threshold-1e-14
            if o["accepted"]:
                sums["collected_W"] += o["power_W"]
    return dict(lines=results, deficit_W=sums["covered_W"]-sums["R_W"]-sums["T_W"], **sums)



def instrument(report, *, channels):
    """Challenge a frozen process shortlist with incoherent calibrated current windows."""
    if not channels:
        raise ValueError("supply named channels")

    def interval(bounds):
        low,high = map(_number,bounds)
        if not 0<=low<=high:
            raise ValueError("expected ordered nonnegative interval")
        return low,high

    def response(bank,channel):
        receiver = channel["receiver"]
        lower,upper = interval(channel["required_A"])
        dark = interval(channel["dark_A"])
        if (not isinstance(channel["source"],str) or not channel["source"].strip()
                or channel["kind"] not in ("synthetic","fitted","measured")):
            raise ValueError("attribute each receiver calibration")
        gains = {}
        for row in channel["response"]:
            w = _number(row["wavelength_nm"])
            if w<=0 or w in gains:
                raise ValueError("use unique positive calibration wavelengths")
            gains[w] = interval(row["A_per_W"])

        def collect(nodes):
            meter = read(dict(bank,nodes=nodes),**receiver)
            terms = [dark]
            missing = []
            for line,out in zip(receiver["lines"],meter["lines"]):
                if line["power_W"]==0 or out["status"]!="covered":
                    continue
                w = line["wavelength_nm"]
                watts = math.fsum(o["power_W"] for o in out["orders"] if o["accepted"])
                if w not in gains:
                    missing.append(w)
                else:
                    terms.append([watts*x for x in gains[w]])
            bounds = [math.fsum(values) for values in zip(*terms)]
            if missing or meter["missing_W"] or meter["unresolved_W"]:
                status = "unresolved"
            elif lower<=bounds[0] and bounds[1]<=upper:
                status = "pass"
            elif bounds[0]>upper or bounds[1]<lower:
                status = "fail"
            else:
                status = "unresolved"
            return dict(status=status,covered_current_A=bounds,meter=meter,
                        missing_calibration_nm=missing)

        fine = collect(bank["nodes"])
        coarse = collect([dict(n,orders=n["coarse"]) for n in bank["nodes"]])
        return dict(status=fine["status"] if fine["status"]==coarse["status"] else "unresolved",
                    fine=fine,coarse=coarse)

    def combine(states):
        if "fail" in states:
            return "fail"
        return "pass" if states and all(s=="pass" for s in states) else "unresolved"

    designs = {}
    for name in report["shortlist"]:
        scenarios = {}
        comparisons = report["validation"][name]
        if [r["record"] for r in comparisons]!=report["holdouts"]:
            raise ValueError("incomplete validation record")
        for key in report["scenarios"]:
            row = report["records"][name][key]
            if row["status"]!="pass":
                raise ValueError("inconsistent shortlist")
            checks = {k:response(row["bank"],c) for k,c in channels.items()}
            scenarios[key] = dict(status=combine([v["status"] for v in checks.values()]),
                                  channels=checks)
        validation = combine([v["comparison"]["status"] for v in comparisons])
        system = combine([r["status"] for r in scenarios.values()])
        designs[name] = dict(validation=validation,system=system,scenarios=scenarios,
                             status=combine([validation,system]))
    return dict(channels=channels,designs=designs,holdouts=report["holdouts"],
                accepted=[name for name,row in designs.items() if row["status"]=="pass"])


if __name__=="__main__":
    with open(sys.argv[1], encoding="utf8") as f:
        operation = instrument if sys.argv[2:]==["--instrument"] else read
        json.dump(operation(json.load(f), **json.load(sys.stdin)),sys.stdout,allow_nan=False)
