"""Synthetic shared-ray thermal endpoints, #7 comment 8229515427."""
from itertools import product
import json
from pathlib import Path
import sys

from flint import arb, acb, ctx
import os_physics
from os_physics.photonics import beam_events
from os_photonics import solve


def events(split):
    root = Path(os_physics.__file__).resolve().parents[1]
    beam = json.loads((root/"studies/beam.json").read_text())
    beam["summary"] = False
    if split:
        for ray,x in zip(beam["rays"],(.00025,.00075)):
            ray["point_m"][0] = x
    report = solve(beam)
    assembly = json.loads((root/"examples/assembly.json").read_text())

    def diagonal(value):
        return [[value if i==j else 0. for j in range(4)] for i in range(4)]

    case = beam_events(assembly,report,source="synthetic OS Photonics beam, bounded clock",
                       equivalent_s=[.001,.001],duration_s=1.,initial_rise_K=[0.]*4,
                       offsets_s=[.25,.75],support_s=[[0.,.5],[.5,1.]],max_rate_per_s=[4.,4.],
                       capacity_J_K=diagonal(.002),conductance_W_K=diagonal(.004))
    for i,q in enumerate(case["segments"][0]["impulses_J"]):
        ray = beam["rays"][i]
        joules = .001*ray["power_W"]*report["result"]["samples"][i]["A"]
        x = ray["point_m"][0]/.001
        for v,f in zip(q,(1-x,x,0,0)):
            assert abs(v-joules*f)<1e-18  # projection check only
    return case


def integrate(segment,j,edges,capacity):
    """K/J and K s/J. Only the symmetric, half-filled supports here."""
    a,b = map(arb,segment["support_s"][j])
    r = arb(segment["max_rate_per_s"][j])
    m = arb(segment["offsets_s"][j])
    assert a+b==2*m and (b-a)*r==2
    d = (b-a)/4
    spans = [(a,a+d),(b-d,b)] if edges else [(m-d,m+d)]
    assert r*sum(v-u for u,v in spans)==1
    assert r*sum((v*v-u*u)/2 for u,v in spans)==m
    k = arb(segment["conductance_W_K"][0][0])
    c = arb(capacity)
    T = arb(segment["duration_s"])

    def accumulate(kernel):
        integral = sum(acb.integral(kernel,u,v) for u,v in spans)
        assert integral.is_finite() and integral.imag.contains(0)
        return integral.real*r

    return dict(end_range_K=accumulate(lambda t,_: ((t-T)*k/c).exp()/c),
                integral_range_K_s=accumulate(lambda t,_: (1-((t-T)*k/c).exp())/k))


def compare(value,span):
    lo,hi = map(arb,span)
    status = ("covered" if lo<=value<=hi else "miss" if value<lo or hi<value else "unresolved")
    return dict(span=span,status=status,lower_margin=str(value-lo),upper_margin=str(hi-value))


def audit(case):
    segment, = case["segments"]
    history = os_physics.solve(dict(case,diagonal_reference=True))["history"][0]
    diagonal = history.pop("diagonal_reference")
    assert history==os_physics.solve(case)["history"][0]
    c = case["capacity_J_K"][0][0]
    k = segment["conductance_W_K"][0][0]
    assert not any(case["initial_rise_K"])
    for matrix,v in ((case["capacity_J_K"],c),(segment["conductance_W_K"],k)):
        assert all(a==(v if i==j else 0) for i,row in enumerate(matrix) for j,a in enumerate(row))
    q = segment["impulses_J"]
    assert len(q)==2 and all(min(row)>=0 and not any(row[2:]) for row in q)
    kernels = [[integrate(segment,j,e,c) for e in (0,1)] for j in (0,1)]
    # At a node the pair of scalar maxima violates the integrated
    # heat equation by this many joules. This is a joint test only.
    excess = []
    for i in (0,1):
        extra = sum(arb(q[j][i])*(c*kernels[j][1]["end_range_K"]+
                                    k*kernels[j][0]["integral_range_K_s"]-1)
                    for j in (0,1))
        assert extra>0
        excess.append(str(extra))
    records = []
    for field in ("end_range_K","integral_range_K_s"):
        for e in product((0,1),repeat=2):
            values = [sum(arb(q[j][i])*kernels[j][e[j]][field] for j in (0,1)) for i in (0,1)]
            record = dict(field=field,pulses=[("center","edges")[s] for s in e],
                          nodes=list(map(str,values)),difference=str(values[0]-values[1]))
            # Mixed schedules may repeat a marginal endpoint. Score
            # only the all-center and all-edge witnesses for that check.
            if e[0]==e[1]:
                for label,bounds in (("ordinary",history),("diagonal",diagonal)):
                    record[label] = [compare(v,bounds[field][i]) for i,v in enumerate(values)]
            records.append(record)

    # Both nodes have the same thermal kernel. Each ray therefore
    # contributes its own kernel times a signed difference of joules.
    assert q[0][0]>q[0][1] and q[1][0]<q[1][1]
    widths = {}
    for field in kernels[0][0]:
        gaps = [abs(pair[1][field]-pair[0][field]) for pair in kernels]
        joint = sum(abs(arb(row[0])-row[1])*gap for row,gap in zip(q,gaps))
        box = sum((arb(row[0])+row[1])*gap for row,gap in zip(q,gaps))
        widths[field] = dict(joint=str(joint),box=str(box),excess=str(box-joint))
    return dict(impulses_J=q,widths=widths,maxima_excess_J=excess,witnesses=records)


if __name__=="__main__":
    with ctx.workprec(160):
        if sys.argv[1:]==["--events"]:
            print(json.dumps(events(False),allow_nan=False))
        else:
            for split in (False,True):
                print(json.dumps(dict(split=split,**audit(events(split))),allow_nan=False))
