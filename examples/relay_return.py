"""Synthetic single-mode return between a dichroic and blocking pairs."""
from math import sqrt, isclose
import json
import sys

from os_photonics import solve
from blocking_pairs import lost_fraction, limit
from read_envelope import exposure, instrument
from receiver_noise import request


def resonant(a, b, rho):
    """Maximum over independent passive T boxes [0,a], [0,b] and loop phase."""
    if not 0 < a <= 1 or not 0 < b <= 1 or not 0 <= rho <= 1:
        raise ValueError("positive power ceilings and passive return amplitude required")
    # Optimize x for fixed y. The envelope increases with y up to
    # the smaller ceiling, so assign y to that smaller ceiling.
    a, b = max(a,b), min(a,b)
    x = min(a, (1-rho)*(1+rho)+rho**2*b)
    # Rationalize 1-rho*sqrt((1-x)*(1-b)) near matched narrow resonances.
    den = ((1-rho)*(1+rho)+rho**2*(x+b-x*b))/(1+rho*sqrt((1-x)*(1-b)))
    return min(1., (sqrt(x)*sqrt(b)/den)**2), x, b


def witness(x, y, rho):
    def mirror(t, sign):
        r = sign*sqrt(1-t)
        return dict(source="synthetic lossless",S=[[[r,0],[sqrt(t),0]],
                                                   [[sqrt(t),0],[-r,0]]])
    relay = dict(source="synthetic matched directional relay",
                 S=[[[0,0],[rho,0]],[[1,0],[0,0]]])
    paths = [dict(task="ports",basis="s",wavelength_nm=532,
                  sections=[mirror(x,-1),relay,mirror(y,sign)]) for sign in (1,-1)]
    return [abs(complex(*r["result"]["outgoing"][1]))**2 for r in solve(paths)]


def evaluate(table, pairs, rho):
    case = request()
    case["exposure"].update(pump_delivery=1.,clipping=dict(
        first_clip_e=20000,max_probability=1e-6,signal_share=.8))
    stats = instrument(table, case)
    if stats["signal"]["uncovered_W"] or stats["pump"]["uncovered_W"]:
        raise ValueError("need covered channels")
    a = stats["pump"]["fraction"][1]
    b = limit(pairs, table["pump_nm"])
    peak,x,y = resonant(a,b,rho)
    low = stats["signal"]["fraction"][0]
    loss = lost_fraction(table,.25)
    # Cauchy-Schwarz with the unfiltered electron measure.
    lower = max(0.,low-loss-2*rho*sqrt((1-low)*loss))
    rate = table["unfiltered_e_s_per_W"]*stats["signal"]["incident_W"]
    pump = stats["exposure"]["pump_e_s"][1]*peak/a
    window = exposure([lower*rate,rate],[0.,pump],case["exposure"])
    return dict(pairs=pairs,return_amplitude=rho,pump_upper=peak,
                peak_box_witness=[x,y],signal_lower=lower,common_time_s=window["common_time_s"])


if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as stream:
        table = json.load(stream)
    for n in (144,160):
        for rho in (0.,.1,.3,.7,1.):
            result = evaluate(table,n,rho)
            x,y = result["peak_box_witness"]
            high,low = witness(x,y,rho)
            assert isclose(high,result["pump_upper"],rel_tol=1e-8)
            assert isclose(low,x*y/(1+rho*sqrt((1-x)*(1-y)))**2,rel_tol=1e-9)
            if rho==1:
                assert x==y and isclose(high,1.) and result["common_time_s"] is None
            if rho==0:
                assert isclose(high,x*y) and result["common_time_s"]
            print(json.dumps(result))
