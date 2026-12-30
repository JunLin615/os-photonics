"""Synthetic time discrimination using one polarization across the input pulse."""
from cmath import exp
from math import pi
from os_photonics import session
from os_photonics.pulse_gate import bounds, orthogonal_pair, delay_marginals, _median


def case(n):
    step = 1.2/(n-1)
    return dict(source="synthetic plate",solver="anisotropic",
                stack=dict(substrate_n=1,layers=[dict(n_u=1,n_v=2,axis_deg=27,thickness_nm=6000)]),
                omega0_rad_fs=2*pi*299.792458/600,domega_rad_fs=step,
                spectrum=[[1e-8*exp(-.5*((i-n//2)*step/.12)**2).real,0.] for i in range(n)],
                gate_fs=[12,28],port="transmitted",minimum_throughput=.90)


def airy(index,start=12):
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
    energy = sum(abs(sum(b*exp(-1j*d*(start+(i+.5)*dt)) for d,b in values))**2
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

    narrow,wide = [bounds(**case(121),trigger_fs=t,run=run)["maximum"]["trigger"]
                   for t in (1,4)]
    assert narrow["outer"][0]>.8 and min(wide["fractions"])<.73
    q = case(121)
    for i,pair in enumerate(q["spectrum"]):
        z = pair[0]*exp(50j*((i-60)*.01)**2)
        pair[:] = [z.real,z.imag]
    chirped = bounds(**q,run=run)
    assert abs(chirped["maximum"]["fraction"]-.56130245)<1e-7
    assert max(abs(a-b) for a,b in zip(chirped["throughput_range"],
                                      coarse["throughput_range"]))<1e-11
    # Two adjacent equal bins through a transparent boundary. The exact
    # peak at shift zero is missed by the odd number of intervals.
    beat = dict(case(121),stack=dict(substrate_n=1,layers=[]),
                spectrum=[[1.,0.],[1.,0.],[0.,0.]],domega_rad_fs=1.,
                gate_fs=[-pi/2,pi/2],trigger_fs=1.,intervals=5)
    check = bounds(**beat,run=run)["maximum"]["trigger"]
    assert max(check["fractions"])<.5+1/pi<=check["outer"][1]
    assert abs(check["curvature_per_fs2"]-1/pi)<1e-12
    print("Trigger",narrow["outer"],wide["outer"],chirped["range"])

    source = dict(case(121),gate_fs=[22,38],delays_fs=[10,-10])
    del source["minimum_throughput"]
    pair = orthogonal_pair(**source,run=run)
    early_fast,early_slow = [airy(i,32)[1] for i in (1,2)]
    expected = [(slow[1]+early_fast)/(fast[0]+slow[0]),
                (fast[1]+early_slow)/(fast[0]+slow[0])]
    assert max(abs(a-b) for a,b in zip(expected,pair["range"]))<3e-7
    assert abs(pair["independent_fraction"]-sum(expected)/2)<3e-7
    for key in ("minimum","maximum"):
        p,q = pair[key]["jones"]
        assert abs(sum(complex(*a).conjugate()*complex(*b) for a,b in zip(p,q)))<1e-12
    same = orthogonal_pair(**dict(source,delays_fs=[0,0]),run=run)
    assert abs(same["range"][1]-same["range"][0])<1e-12
    print("Orthogonal pair",pair["throughput"],pair["range"],pair["independent_fraction"])

    hist = delay_marginals(**source,weights=[.5,.5],run=run)
    assert max(abs(a-b) for a,b in zip(hist["attained"],pair["range"]))<1e-10
    q = dict(source,delays_fs=[10.,-10.,0.],weights=[.4,.4,.2])
    three = delay_marginals(**q,run=run)
    assert three["balance_error"]<1e-12
    assert abs(three["attained"][1]-three["outer"][1])<1e-8
    assert abs(three["attained"][1]-three["attained"][0]
               -.8*(pair["range"][1]-pair["range"][0]))<1e-9
    assert three["outer"][1]<.8
    print("Delay histogram",three["outer"],three["attained"])
    # Regular tetrahedron, shifted away from zero.
    tetra = [[a+3,b-2,a*b] for a in (-1,1) for b in (-1,1)]
    upper,lower,_ = _median(tetra,[.25]*4)
    assert max(abs(r-3**.5) for r in (upper,lower))<1e-12
    upper,lower,_ = _median([[0,0,0],[0,0,0],[1,1,0]],[.3,.4,.3])
    assert max(abs(r-.3*2**.5) for r in (upper,lower))<1e-12

    from math import cos, sin
    monitor = dict(axis=[cos(.3*pi),sin(.3*pi),0.],power=[.95,.05],
                   gate_fs=[2,18],reading=.3926,error=.005)
    def observed(**changes):
        return orthogonal_pair(**source,monitor=dict(monitor,**changes),run=run)
    measured = observed()
    loose = observed(error=.02)
    assert .809<measured["range"][0]<.811 and loose["range"][0]<.8
    assert observed(reading=.5)["status"]=="infeasible"
    reverse = observed(gate_fs=[-18,-2],reading=.03054)
    assert reverse["monitor"]["gain"]<0 and reverse["range"][0]>.8
    blind = observed(gate_fs=[-12,12],reading=.25,error=.25)
    assert max(abs(a-b) for a,b in zip(blind["range"],pair["range"]))<1e-11
    across = observed(axis=[0.,0.,1.],reading=.21157)
    assert across["range"][0]<.021 and across["range"][1]>.82
    print("Incident monitor",measured["range"],loose["range"],reverse["range"])
