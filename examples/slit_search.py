"""Synthetic two-point slit search and independent denser field replay."""
import json
import sys

from os_photonics import session
from os_photonics.redistribute import minimax, rank_segments, crossing_interval


def costs(run, plate, points, samples, gradient, steps=None):
    # Incoherent sum of four separately coherent beams. Primary output W.
    coefficients = [.973e-3,.027e-3,-.05e-6,-.05e-6]
    keys = list(dict.fromkeys((angle,w,p) for angle,line in points
                              for w in (532,line) for p in ("s","p")))
    batch = [dict(task="walkoff",source="synthetic iterative D490",
                  waist_nm=300000,slit_nm=[380000,680000],slit_sensitivity=gradient,
                  angular_samples=samples,stack=dict(plate,coherence=1,
                  angle_deg=a,wavelength_nm=w,polarization=p)) for a,w,p in keys]
    if steps:
        for q in batch:
            q["slit_layer_steps"] = steps
    data = {key:r["result"] for key,r in zip(keys,run(batch))}
    result = []
    for a,line in points:
        ports = [data[a,w,p] for w in (532,line) for p in ("s","p")]
        angular = [r["angular"] for r in ports]
        watts = [c*v["slit_T"] for c,v in zip(coefficients,angular)]
        record = dict(angle_deg=a,signal_nm=line,baseline=sum(watts),
                      pump_W=sum(watts[:2]),signal_W=-10*sum(watts[2:]),
                      sampled=all(v["status"]=="sampled" for v in ports),
                      grid_change=max(v["change"] for v in angular))
        if gradient:
            record["slopes"] = [sum(c*v for c,v in zip(coefficients,row)) for row in
                                zip(*(r["slit_T_per_nm"][:-1] for r in angular))]
        if steps:
            changed = [sum(c*v for c,v in zip(coefficients,row)) for row in
                       zip(*(r["slit_step_T"] for r in angular))]
            record["step_cost_W"] = changed
            record["step_error_W"] = [
                None if None in row else sum(abs(c)*v for c,v in zip(coefficients,row))
                for row in zip(*(r["step_error"] for r in angular))]
        result.append(record)
    return result


def search(run, device):
    # A small coarse-grid proposal budget. Never infer acceptance from this grid.
    points = [(46,687.25),(45,581.375)]
    weights = [[k,40-k] for k in range(41)]
    history = []
    trial = device
    best = float("inf")
    for step in range(22):
        metrics = costs(run,trial,points,32,True)
        worst = max(r["baseline"] for r in metrics)
        history.append(dict(step=step,worst_W=worst,
                            grid_change=max(r["grid_change"] for r in metrics),
                            sampled=all(r["sampled"] for r in metrics)))
        if worst>=best:
            break
        best,chosen = worst,trial
        if worst<=0 or step==21:
            break
        options = [minimax(trial["layers"],metrics,.25,h,4*h,weights) for h in (1,2,3)]
        pick = min(options,key=lambda v:v["upper"])
        if pick["upper"]>=worst:
            break
        history[-1].update(delta_ticks=pick["delta_ticks"],predicted_W=pick["upper"])
        trial = dict(device,layers=pick["layers"])
    final = costs(run,chosen,points+[(45,687.25),(46,581.375),(45,623.5),(44,687.25)],128,False)
    for key in ("H","L"):
        def total(stack):
            return sum(v["thickness_nm"] for v in stack["layers"] if v["material_id"]==key)
        assert total(chosen)==total(device)
    return dict(source="synthetic D490, separate coherent lines",history=history,
                device=dict(chosen,coherence=1),search_points=final[:2],
                previous_nominal=final[2],held_out=final[3:])


def quarter_blends():
    return [[i,j,k,4-i-j-k] for i in range(5) for j in range(5-i) for k in range(5-i-j)]


def exchange(run, previous):
    """Recycle the old failure as training. Reserve new conditions before proposing."""
    device = previous["device"]
    training = previous["search_points"]+[previous["previous_nominal"],previous["held_out"][0]]
    points = [(r["angle_deg"],r["signal_nm"]) for r in training]
    unseen = [(45.5,581.375),(46,581.5),(46,580.5),(44.5,623.5)]
    blends = quarter_blends()
    best = max(r["baseline"] for r in training)
    history = []
    for step in range(8):
        model = costs(run,device,points,32,True)
        proposals = [minimax(device["layers"],model,.25,h,4*h,blends) for h in (1,2,3)]
        chosen = min(proposals,key=lambda a:a["upper"])
        if not any(chosen["delta_ticks"]):
            break
        trial = dict(device,layers=chosen["layers"])
        actual = costs(run,trial,points,128,False)
        maximum = max(r["baseline"] for r in actual)
        accepted = all(r["sampled"] for r in actual) and maximum<best
        history.append(dict(predicted_W=chosen["upper"],worst_W=maximum,accepted=accepted,
                            proposal_sampled=all(r["sampled"] for r in model),
                            delta_ticks=chosen["delta_ticks"]))
        if not accepted:
            break
        best,device,training = maximum,trial,actual
        if best<=0:
            break
    for key in ("H","L"):
        def total(stack):
            return sum(v["thickness_nm"] for v in stack["layers"] if v["material_id"]==key)
        assert total(previous["device"])==total(device)
    return dict(history=history,device=device,training=training,
                held_out=costs(run,device,unseen,128,False))


def challenge(run, report):
    # One common manufacturing error across both spectral lines and polarizations.
    plate = report["device"]
    steps = [dict(layer=j,delta_nm=delta) for j,l in enumerate(plate["layers"])
             for delta in (-.25,.25)
             if l["bounds_nm"][0]<=l["thickness_nm"]+delta<=l["bounds_nm"][1]]
    if not steps:
        return dict(status="no_feasible_steps")
    worst = max(report["training"],key=lambda r:r["baseline"])
    points = [(worst["angle_deg"],worst["signal_nm"])]
    data, = costs(run,plate,points,128,True,steps)
    trials = data.pop("step_cost_W")
    errors = data.pop("step_error_W")
    upper = None if None in errors else max(max(data["baseline"],v)+e for v,e in zip(trials,errors))
    ranking = rank_segments(data["baseline"],trials,errors)
    possible = sorted({steps[i]["layer"] for i in ranking["possible"]})
    slopes = data.pop("slopes")
    j = max(range(len(trials)), key=trials.__getitem__)
    error = max(abs(v-data["baseline"]-slopes[s["layer"]]*s["delta_nm"])
                for s,v in zip(steps,trials))
    layers = [dict(l) for l in plate["layers"]]
    layers[steps[j]["layer"]]["thickness_nm"] += steps[j]["delta_nm"]
    direct, = costs(run,dict(plate,layers=layers),points,128,False)
    assert abs(trials[j]-direct["baseline"])<1e-17
    return dict(status="sampled" if data["sampled"] and direct["sampled"] else "unresolved",
                original=data,alternatives=len(steps),worst_step=steps[j],worst=direct,
                maximum_linear_mismatch_W=error,steps=steps,cost_W=trials,
                interpolation_W=errors,continuous_upper_W=upper,
                peak_W=[ranking['lower'],ranking['upper']],possible_layers=possible)


def redistribute_error(run, report):
    """Conserve the missing tick from the worst isolated decrement."""
    challenge = report["challenge"]
    step = challenge["worst_step"]
    plate = report["device"]
    layers = plate["layers"]
    donor, amount = step["layer"], -step["delta_nm"]
    if amount<=0:
        return dict(status="no_decrement")
    source = layers[donor]
    steps = [dict(**step,partner=dict(layer=i,delta_nm=amount))
             for i,l in enumerate(layers) if i!=donor and l["n"]==source["n"]
             and l["material_id"]==source["material_id"]
             and l["thickness_nm"]+amount<=l["bounds_nm"][1]]
    if not steps:
        return dict(status="no_recipient")
    worst = challenge["original"]
    points = [(worst["angle_deg"],worst["signal_nm"])]
    row, = costs(run,plate,points,128,False,steps)
    values,errors = row["step_cost_W"],row["step_error_W"]
    envelope = rank_segments(row["baseline"],values,errors)
    checks = []
    for index in (min(range(len(values)),key=values.__getitem__),
                  max(range(len(values)),key=values.__getitem__)):
        recipient = steps[index]["partner"]["layer"]
        changed = [dict(l) for l in layers]
        changed[donor]["thickness_nm"] -= amount
        changed[recipient]["thickness_nm"] += amount
        assert sum(l["thickness_nm"] for l in layers)==sum(l["thickness_nm"] for l in changed)
        direct, = costs(run,dict(plate,layers=changed),points,128,False)
        assert abs(direct["baseline"]-values[index])<1e-17
        checks.append(dict(recipient=recipient,**direct))
    crossing = None
    j = max(range(len(values)),key=values.__getitem__)
    if row["baseline"]<0<values[j]:
        recipient = steps[j]["partner"]["layer"]
        lo,hi = crossing_interval(row["baseline"],values[j],errors[j])
        middle = (lo+hi)/2
        tests = []
        for f in (lo/2,middle,(1+hi)/2):
            changed = [dict(l) for l in layers]
            changed[donor]["thickness_nm"] -= amount*f
            changed[recipient]["thickness_nm"] += amount*f
            direct, = costs(run,dict(plate,layers=changed),points,128,False)
            tests.append(dict(amount_nm=f*amount,cost_W=direct["baseline"],
                              sampled=direct["sampled"]))
        assert tests[0]["cost_W"]<0<tests[-1]["cost_W"]
        crossing = dict(recipient=recipient,range_nm=[amount*lo,amount*hi],tests=tests)
    points_ok = crossing is None or all(t["sampled"] for t in crossing["tests"])
    return dict(status="sampled" if points_ok and row["sampled"] and all(c["sampled"] for c in checks)
                else "unresolved",donor=donor,amount_nm=amount,checks=checks,
                nominal_W=row["baseline"],isolated_W=challenge["worst"]["baseline"],
                steps=steps,cost_W=values,error_W=errors,continuous_peak_W=envelope,crossing=crossing)


def restart(run, previous):
    """Compare a large linearized jump to conservative moves from one checkpoint."""
    device = previous["device"]
    points = [(r["angle_deg"],r["signal_nm"]) for r in previous["training"]]
    revisit = [(r["angle_deg"],r["signal_nm"]) for r in previous["held_out"]]
    stress = [(46,w) for w in (580,575,570,555)]
    history = []
    incumbent = float("inf")
    trial = device
    weights = quarter_blends()
    for step in range(20):
        model = costs(run,trial,points,32,True)
        worst = max(r["baseline"] for r in model)
        if worst >= incumbent:
            break
        chosen, incumbent = trial, worst
        if step==0:
            jump = minimax(device["layers"],model,.25,12,48,weights)
            check = costs(run,dict(device,layers=jump["layers"]),points,128,False)
            large = dict(predicted_W=jump["upper"],actual_W=max(r["baseline"] for r in check),
                         sampled=all(r["sampled"] for r in check),delta_ticks=jump["delta_ticks"])
        if worst<=0 or step==19:
            break
        options = [minimax(trial["layers"],model,.25,h,4*h,weights) for h in (1,2,3)]
        pick = min(options,key=lambda v:v["upper"])
        if not any(pick["delta_ticks"]):
            break
        history.append(dict(delta_ticks=pick["delta_ticks"],predicted_W=pick["upper"]))
        trial = dict(device,layers=pick["layers"])
    fine = costs(run,chosen,points+revisit+stress,128,False)
    report = dict(training=fine[:4],device=chosen)
    return dict(**report,large_step=large,proposals=history,revisited=fine[4:8],
                stress=fine[8:],challenge=challenge(run,report))


if __name__ == "__main__":
    with open(sys.argv[1],encoding="utf8") as stream:
        plate = json.load(stream)["device"]
    with session() as run:
        report = search(run,plate)
        report['exchange'] = exchange(run,report)
        report["challenge"] = challenge(run,report["exchange"])
        result = report["restart"] = restart(run,report["exchange"])
        paired = result["redistribution"] = redistribute_error(run,result)
        print(json.dumps(dict(redistribution={k:v for k,v in paired.items()
                                               if k not in ("steps","cost_W","error_W")})))
        print(json.dumps(dict(restart=dict(
            points_nW={key:[r["baseline"]*1e9 for r in result[key]]
                       for key in ("training","revisited","stress")},
            jump=result["large_step"],peak_W=result["challenge"]["peak_W"],
            layer=result["challenge"]["worst_step"],
            sampled=all(r["sampled"] for key in ("training","revisited","stress") for r in result[key])))))
        print(json.dumps(dict(single_layer={k:v for k,v in report["challenge"].items()
                                             if k not in ("steps","cost_W","interpolation_W")})))
        print(json.dumps(dict(exchange={k:v for k,v in report['exchange'].items() if k!='device'})))
    assert all(r["sampled"] and r["baseline"]<0 for r in report["search_points"])
    assert report["previous_nominal"]["baseline"]<0
    assert all(r["sampled"] for r in report["held_out"])
    assert 12e-9 < report["held_out"][0]["baseline"] < 13e-9
    if len(sys.argv)>2:
        with open(sys.argv[2],"x",encoding="utf8") as stream:
            json.dump(report,stream,allow_nan=False)
    print(json.dumps({key:report[key] for key in ("search_points","previous_nominal","held_out")}))
