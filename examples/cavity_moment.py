"""Check attainable steady transmission from the first fringe moment alone."""
import cmath
import json
import math
import subprocess
import sys

from os_photonics.cavity_moment import bound
from relay_phase import replay


def verify(packet,result):
    x,y = packet["power_T"]
    g = math.sqrt((1-x)*(1-y))
    for name in ("minimum","maximum"):
        point = result[name]
        atoms = point["atoms_rad_weight"]
        mean = sum(cmath.exp(1j*p)*w for p,w in atoms)
        assert abs(mean-complex(*point["mean_phasor"]))<1e-12
        assert abs(mean-complex(*packet["mean_phasor"]))<=packet["radius"]+1e-12
        response = sum(w*x*y/abs(1-g*cmath.exp(1j*p))**2 for p,w in atoms)
        assert math.isclose(response,point["T"],rel_tol=1e-8,abs_tol=1e-14)


if __name__=="__main__":
    with open(sys.argv[1],encoding="utf8") as stream:
        table = json.load(stream)
    for pol in ("s","p"):
        carrier = replay(table,pol)
        packet = dict(source="synthetic steady phase ensemble",power_T=carrier["power_T"],
                      mean_phasor=[0,0],radius=0)
        result = json.loads(subprocess.check_output(
            [sys.executable,"-m","os_photonics.cavity_moment"],input=json.dumps(packet),text=True))
        verify(packet,result)
        lo,hi = [result[k]["T"] for k in ("minimum","maximum")]
        assert lo < carrier["uniform_mean"] < hi
        assert math.isclose(hi,.5*(carrier["peak"]+carrier["minimum"]),rel_tol=1e-7)
        print(json.dumps(dict(pol=pol,packet=packet,T=[lo,hi],uniform=carrier["uniform_mean"])))
    example = dict(packet,power_T=[.2,.35],mean_phasor=[.3,.4],radius=.2)
    result = bound(**example)
    verify(example,result)
    for i in range(64):
        m = .3+.4j+.2*cmath.exp(1j*math.tau*i/64)
        fixed = dict(example,mean_phasor=[m.real,m.imag],radius=0)
        row = bound(**fixed)
        verify(fixed,row)
        assert result["minimum"]["T"]-1e-12<=row["minimum"]["T"]
        assert result["maximum"]["T"]+1e-12>=row["maximum"]["T"]
    # A known deterministic return and a reflection-free second port.
    for power,m in [([.4,.6],[0.,1.]),([.4,1.],[.3,.2])]:
        fixed = dict(example,power_T=power,mean_phasor=m,radius=0.)
        row = bound(**fixed)
        verify(fixed,row)
        assert math.isclose(row["minimum"]["T"],row["maximum"]["T"])
