"""Sample correlated process errors, then challenge the frozen shortlist."""
from copy import deepcopy
import json
import sys

from . import order_bank, order_meter
from .rcwa import _real


def _fabricate(solver, geometry, changes, min_width, min_depth):
    result = deepcopy(geometry)
    layers = result["layers"]
    if len(layers)!=len(changes):
        raise ValueError("one perturbation per layer")
    failures = []
    for i,(layer,delta) in enumerate(zip(layers,changes)):
        allowed = {"depth_nm","dx_nm","dy_nm" if solver=="crossed" else "edges_nm"}
        if solver=="crossed":
            allowed.update(("edges_x_nm","edges_y_nm"))
        if set(delta)-allowed:
            raise ValueError("unsupported fabrication parameter")
        depth = _real(layer["thickness_nm"])+_real(delta.get("depth_nm",0),False)
        layer["thickness_nm"] = depth
        if depth < min_depth:
            failures.append(dict(layer=i,thickness_nm=depth))
        dx = _real(delta.get("dx_nm",0),False)
        if solver=="rcwa":
            layer["shift_nm"] = _real(layer.get("shift_nm",0),False)+dx
            segments = layer["segments"]
            offsets = delta.get("edges_nm",[0]*(len(segments)-1))
            if len(offsets)!=len(segments)-1:
                raise ValueError("one offset per internal boundary")
            edges = [0]+[_real(x,False) for x in offsets]+[0]
            widths = [_real(w)+edges[j+1]-edges[j] for j,(w,n) in enumerate(segments)]
            layer["segments"] = [[w,n] for w,(_,n) in zip(widths,segments)]
        else:
            layer["shift_x_nm"] = _real(layer.get("shift_x_nm",0),False)+dx
            layer["shift_y_nm"] = _real(layer.get("shift_y_nm",0),False)+_real(delta.get("dy_nm",0),False)
            widths = []
            for axis, count, period in (("x",len(layer["indices"][0]),result["period_nm"]),
                                        ("y",len(layer["indices"]),result.get("period_y_nm",result["period_nm"]))):
                key = "widths_"+axis+"_nm"
                nominal = layer.get(key, [period/count]*count)
                if len(nominal)!=count or abs(sum(_real(v) for v in nominal)/_real(period)-1)>=1e-12:
                    raise ValueError("partition must span the period")
                shifts = delta.get("edges_"+axis+"_nm")
                if shifts is not None:
                    if len(shifts)!=count-1:
                        raise ValueError("one offset per internal line")
                    edge = [0]+[_real(x,False) for x in shifts]+[0]
                    nominal = layer[key] = [v+edge[k+1]-edge[k] for k,v in enumerate(nominal)]
                widths.extend(nominal)
        if min(widths)<min_width:
            failures.append(dict(layer=i,minimum_element_nm=min(widths)))
    return result, failures


def _check(bank, receiver, lower_W, upper_W):
    if not 0<=_real(lower_W,False)<=_real(upper_W,False):
        raise ValueError("invalid acceptance window")
    def meter(nodes):
        return order_meter.read(dict(bank,nodes=nodes),**receiver)
    fine = meter(bank["nodes"])
    coarse = meter([dict(n,orders=n["coarse"]) for n in bank["nodes"]])
    def accepts(m):
        return lower_W<=m["collected_W"]<=upper_W
    if fine["unresolved_W"] or fine["missing_W"] or accepts(fine)!=accepts(coarse):
        status = "unresolved"
    else:
        status = "pass" if accepts(fine) else "fail"
    return dict(status=status, fine=fine, coarse_W=coarse["collected_W"])


def solve(*, model, designs, scenarios, min_width_nm, min_depth_nm, requirements, holdouts=None):
    """Keep all candidates and numerical failures. Holdouts never alter screening."""
    if not designs or not scenarios or not requirements or model["solver"] not in ("rcwa","crossed"):
        raise ValueError("require designs, scenarios, requirements and known solver")
    for h in holdouts or []:
        if h["kind"] not in ("synthetic","measured","independent_numerical","analytic") or not h["source"].strip():
            raise ValueError("describe holdout origin")
        if h["scenario"] not in scenarios:
            raise ValueError("unknown holdout scenario")
    records, shortlist = {}, []
    for label, geometry in designs.items():
        rows = records[label] = {}
        for name, changes in scenarios.items():
            actual, violations = _fabricate(model["solver"],geometry,changes,
                                            _real(min_width_nm),_real(min_depth_nm))
            if violations:
                rows[name] = dict(status="process_violation",geometry=actual,violations=violations)
                continue
            bank = order_bank.solve(**model,geometry=actual)
            if bank["status"]=="missing_dependency":
                return bank
            checks = [_check(bank,**q) for q in requirements]
            states = [c["status"] for c in checks]
            status = "fail" if "fail" in states else "unresolved" if "unresolved" in states else "pass"
            rows[name] = dict(status=status,bank=bank,checks=checks)
        if all(row["status"]=="pass" for row in rows.values()):
            shortlist.append(label)
    validation = {}
    for label in shortlist:
        validation[label] = []
        for h in holdouts or []:
            bank = records[label][h["scenario"]]["bank"]
            observed = _real(h["observed_W"],False)
            radius = _real(h["tolerance_W"],False)
            if min(observed,radius)<0:
                raise ValueError("negative reading or tolerance")
            check = _check(bank,h["receiver"],max(0,observed-radius),observed+radius)
            validation[label].append(dict(record=h,comparison=check))
    return dict(status="computed",records=records,shortlist=shortlist,validation=validation,
                requirements=requirements,scenarios=scenarios,designs=designs,
                min_width_nm=min_width_nm,min_depth_nm=min_depth_nm,holdouts=holdouts or [],model=model)


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
