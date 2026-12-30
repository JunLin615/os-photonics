"""Actual synthetic plate and blocker amplitudes at one pump point."""
import cmath
import json
import sys
from math import asin, cosh, isclose, log, pi, sqrt

from os_photonics import solve
from blocking_pairs import LOW, RATIO


def arc(first, second, ceiling):
    """Open failing arc in round-trip relay phase modulo 2 pi."""
    if not 0 < ceiling < 1:
        raise ValueError("use a power fraction strictly between zero and one")
    gain = complex(*first[1][1])*complex(*second[0][0])
    g = abs(gain)
    if not 0 < g < 1:
        raise ValueError("require a nonzero stable return")
    direct = abs(complex(*first[1][0])*complex(*second[1][0]))**2
    peak = direct/(1-g)**2
    minimum = direct/(1+g)**2
    if ceiling < minimum:
        width = 2*pi
    elif ceiling >= peak:
        width = 0.
    else:
        width = 4*asin(sqrt(min(1.,(direct/ceiling-(1-g)**2)/(4*g))))
    return dict(resonance_rad=(-cmath.phase(gain))%(2*pi),width_rad=width,
                failing_fraction=width/(2*pi),uniform_mean=direct/((1-g)*(1+g)),
                single_pass=direct,peak=peak,minimum=minimum,ceiling=ceiling,
                all_fail=ceiling<minimum)


def mirrors(model, pol, pairs=160):
    stack = model["stack"]
    # Front and rear coatings in the export are nominal, substrate fixed.
    def scaled(rows):
        return [dict(r,thickness_nm=r["thickness_nm"]*1.01) for r in rows]
    layers = scaled(stack["layers"])+[
        dict(n=stack["substrate_n"],thickness_nm=stack["substrate_thickness_nm"])
    ]+scaled(stack["back_layers"])
    pair = [dict(n=n,thickness_nm=532/(4*n)) for n in (LOW*RATIO,LOW)]
    base = dict(task="filmports",wavelength_nm=532,polarization=pol)
    return [dict(base,incident_n=1,substrate_n=1,angle_deg=46,layers=layers),
                       dict(base,incident_n=LOW,substrate_n=LOW,layers=pair*pairs)]


def replay(model, pol, pairs=160, ceiling=1e-5):
    responses = solve(mirrors(model,pol,pairs))
    first,second = [r["result"]["S"] for r in responses]
    assert isclose(abs(complex(*second[1][0]))**2,1/cosh(pairs*log(RATIO))**2,rel_tol=1e-9)
    result = arc(first,second,ceiling)
    center = result["resonance_rad"]
    half = result["width_rad"]/2
    def trial(phi):
        z = cmath.exp(.5j*phi)
        t = [z.real,z.imag]
        gap = dict(source="synthetic matched mode converter",S=[[[0,0],t],[t,[0,0]]])
        return dict(task="ports",wavelength_nm=532,basis=pol,sections=[
            dict(source="synthetic 36 layer plate",S=first),gap,
            dict(source="synthetic blocker",S=second)])
    offsets = [0,pi,-half,half,.5*half,2*half]
    readings = [abs(complex(*v["result"]["outgoing"][1]))**2
                for v in solve([trial(center+x) for x in offsets])]
    assert isclose(readings[0],result["peak"],rel_tol=1e-8)
    assert isclose(readings[1],result["minimum"],rel_tol=1e-8)
    if 0 < half < pi/2:
        assert all(isclose(v,ceiling,rel_tol=1e-8) for v in readings[2:4])
        assert readings[4]>ceiling>readings[5]
    return dict(result,power_T=[abs(complex(*s[1][0]))**2 for s in (first,second)],
                polarization=pol,offsets_rad=offsets,direct_port_power=readings)


if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as stream:
        table = json.load(stream)
    s,p = [replay(table,pol) for pol in ("s","p")]
    for row in (s,p):
        assert row["single_pass"] < row["ceiling"] < row["peak"]
        print(json.dumps(row))
    assert s["uniform_mean"] < s["ceiling"] < p["uniform_mean"]
