"""Synthetic time discrimination using one polarization across the input pulse."""
from cmath import exp
from math import pi
from os_photonics import session
from os_photonics.pulse_gate import bounds


def case(n):
    step = 1.2/(n-1)
    return dict(source="synthetic plate",solver="anisotropic",
                stack=dict(substrate_n=1,layers=[dict(n_u=1,n_v=2,axis_deg=27,thickness_nm=6000)]),
                omega0_rad_fs=2*pi*299.792458/600,domega_rad_fs=step,
                spectrum=[[1e-8*exp(-.5*((i-n//2)*step/.12)**2).real,0.] for i in range(n)],
                gate_fs=[12,28],port="transmitted",minimum_throughput=.90)


def airy(index):
    # Sum all internal reflections analytically and integrate the
    # time-domain intensity independently of the lag/sinc formula.
    q = case(121)
    dw = q["domega_rad_fs"]
    r2 = ((index-1)/(index+1))**2
    values = []
    for j,(a,_) in enumerate(q["spectrum"]):
        delta = (j-60)*dw
        p = exp(1j*(q["omega0_rad_fs"]+delta)*index*6000/299.792458)
        values.append((delta,a*(1-r2)*p/(1-r2*p*p)))
    incident = sum(a*a for a,_ in q["spectrum"])
    total = sum(abs(b)**2 for _,b in values)/incident
    dt = 16/1024
    energy = sum(abs(sum(b*exp(-1j*d*(12+(i+.5)*dt)) for d,b in values))**2
                 for i in range(1024))*dt*dw/(2*pi*incident)
    return total,energy


with session() as run:
    coarse,fine = [bounds(**case(n),run=run) for n in (121,241)]
    fast,slow = airy(1),airy(2)
    mix = (.9-slow[0])/(fast[0]-slow[0])
    exact = [(mix*fast[1]+(1-mix)*slow[1])/.9,fast[1]/fast[0]]
    assert max(abs(a-b) for a,b in zip(coarse["range"],exact))<2e-7
    assert max(abs(a-b) for a,b in zip(coarse["range"],fine["range"]))<1e-6
    assert abs(coarse["minimum"]["throughput"]-.9)<1e-10
    assert bounds(**dict(case(121),port="reflected"),run=run)["status"]=="infeasible"
    print("Pulse gate",coarse["range"],fine["range"],exact)
