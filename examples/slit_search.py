"""Synthetic two-point slit search and independent denser field replay."""
import json
import sys

from os_photonics import session
from os_photonics.redistribute import minimax


def costs(run, plate, points, samples, gradient):
    # Incoherent sum of four separately coherent beams. Primary output W.
    coefficients = [.973e-3,.027e-3,-.05e-6,-.05e-6]
    keys = list(dict.fromkeys((angle,w,p) for angle,line in points
                              for w in (532,line) for p in ("s","p")))
    batch = [dict(task="walkoff",source="synthetic iterative D490",
                  waist_nm=300000,slit_nm=[380000,680000],slit_sensitivity=gradient,
                  angular_samples=samples,stack=dict(plate,coherence=1,
                  angle_deg=a,wavelength_nm=w,polarization=p)) for a,w,p in keys]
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


if __name__ == "__main__":
    with open(sys.argv[1],encoding="utf8") as stream:
        plate = json.load(stream)["device"]
    with session() as run:
        report = search(run,plate)
    assert all(r["sampled"] and r["baseline"]<0 for r in report["search_points"])
    assert report["previous_nominal"]["baseline"]<0
    assert all(r["sampled"] for r in report["held_out"])
    assert 12e-9 < report["held_out"][0]["baseline"] < 13e-9
    if len(sys.argv)>2:
        with open(sys.argv[2],"x",encoding="utf8") as stream:
            json.dump(report,stream,allow_nan=False)
    print(json.dumps({key:report[key] for key in ("search_points","previous_nominal","held_out")}))
