"""Resolve a neighboring longitudinal resonance of the synthetic relay."""
import cmath
import json
from math import tau
import sys

from os_photonics import session
from relay_phase import mirrors


def evaluate(run,table,pol):
    stacks = mirrors(table,pol)
    delay = 1e-9
    def at(df):
        wavelength = 1/(1/532+df/299792458e9)
        if not 531.99<=wavelength<=532.01:
            raise ValueError("outside pump band")
        rows = run([dict(s,wavelength_nm=wavelength) for s in stacks])
        left,right = [v["result"]["S"] for v in rows]
        loop = complex(*left[1][1])*complex(*right[0][0])
        return wavelength,left,right,loop

    origin = at(0)[-1]
    def residual(df):
        return tau*(df*delay-1)+cmath.phase(at(df)[-1]/origin)

    def read(df):
        w,a,b,loop = at(df)
        phi = tau*df*delay-cmath.phase(origin)
        z = cmath.exp(.5j*phi)
        t = [z.real,z.imag]
        sections = [dict(source="plate",S=a),
                    dict(source="ideal matched relay",S=[[[0,0],t],[t,[0,0]]]),
                    dict(source="blocker",S=b)]
        y = run(dict(task="ports",basis=pol,wavelength_nm=w,sections=sections))["result"]
        field = complex(*y["outgoing"][1])
        direct = complex(*a[1][0])*complex(*b[1][0])*z/(1-z*z*loop)
        assert abs(field-direct)<1e-8
        assert abs(abs(complex(*y["outgoing"][0]))**2+abs(field)**2-1)<1e-8
        return dict(detuning_Hz=df,wavelength_nm=w,T=abs(field)**2,
                    phase_error_rad=cmath.phase(loop*z*z))

    # Local derivative compared at two steps. No unwrapping over wide bands.
    def extra(h):
        return cmath.phase(at(h)[-1]/at(-h)[-1])/(2*tau*h)
    coarse, fine = extra(1e8), extra(5e7)
    assert abs(coarse-fine)<1e-14
    estimate = 1/(delay+fine)
    a,b = .98e9,1e9
    l,r = residual(a),residual(b)
    assert l<0<r
    for _ in range(8):
        c = a-l*(b-a)/(r-l)
        v = residual(c)
        if abs(v)<1e-9:
            break
        if v<0:
            a,l = c,v
        else:
            b,r = c,v
    assert abs(v)<1e-9
    carrier,frozen,linear,shifted = map(read,[0,1/delay,estimate,c])
    assert frozen["T"]<1e-5<shifted["T"]
    assert abs(c-estimate)<abs(c-1/delay)
    # Freeze g locally only for a width estimate. Recompute both mirrors
    # on either side of the predicted half-power crossings.
    g = abs(at(c)[-1])
    half = (1-g)/(tau*(delay+fine)*g**.5)
    held = [read(c+k*half) for k in (-1.1,-.9,.9,1.1)]
    assert [v["T"]>shifted["T"]/2 for v in held]==[False,True,True,False]
    return dict(half_width_Hz=half,held=held,pol=pol,carrier=carrier,extra_delay_s=[coarse,fine],
                relay_only=frozen,linear=linear,shifted=shifted)


if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as stream:
        table = json.load(stream)
    with session() as run:
        for pol in ("s","p"):
            print(json.dumps(evaluate(run,table,pol)))
