"""Two-color grating. Calibrate downstream, test closer to the surface."""
from math import pi
from os_photonics import solve
from os_photonics.beat_calibration import infer

def experiment():
    case = solve({"task":"examples"})["crossedbeat"]
    def request(z,step):
        a,b = case["lines"]
        return dict(case,z_nm=z,lines=[a,dict(b,phase_rad=step)])
    gates = [(1400,0),(1400,2*pi/3),(1400,-2*pi/3),(0,0)]
    # Unknown common phase, gain and baseline. Direct field recomputation
    # generates the observations, independent of the interval inversion.
    delta = .55
    nominal = solve([request(z,t) for z,t in gates])
    raw = solve([request(z,t+delta) for z,t in gates])
    def packet(model):
        rows = []
        for i,(prediction,measurement) in enumerate(zip(nominal,raw)):
            energy = measurement["result"]["full"]["upper_forward_J"]
            value = 1.02*energy+.03e-18
            coeff = prediction["result"][model]["phase_scan"]["coefficients_J"]
            rows.append(dict(id=str(i),coefficients_J=coeff,saturated=False,
                             reading_J=[value-.005e-18,value+.005e-18]))
        return dict(source="synthetic "+model,clock=case["clock"],gain=[.8,1.3],
                    offset_J=[-.3e-18,.3e-18],fit=rows[:3],holdout=rows[3:])
    return [packet(name) for name in ("full","radiative")]


if __name__=="__main__":
    import json
    for request in experiment():
        fit = infer(**request)
        print(json.dumps(dict(request=request,result=fit)))
