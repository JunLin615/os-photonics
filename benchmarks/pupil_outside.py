"""Out-of-band photons and unseen power, issue #7 comment 8223912377."""
from numpy.polynomial.legendre import leggauss
from os_photonics.pupil_spectrometer import compare
from pupil_analyzer import matrix
from pupil_wings import inputs, measure, offsets, oracle, simulate


def residual(n):
    x,w = leggauss(n)
    value = 0.
    for i,a in zip(x,w):
        for j,b in zip(x,w):
            u,v = .735+.001*i,.001*j
            h = u*u+v*v
            t = (u*u*matrix(630,1,h,"p")+v*v*matrix(630,1,h,"s"))/h
            value += a*b*t/4
    return .95*(value-.04)


if __name__=="__main__":
    line = residual(8)
    print("Line alone",line)
    assert abs(line-residual(4))<1e-10
    decisions = []
    for sign,core in zip((1,-1),oracle(16,5)):
        for fraction,cap in ((.001,126),(.01,0)):
            # In the blind case keep counts fixed by varying brightness.
            frames,shares = simulate(sign,line_fraction=fraction if cap else 0)
            frames[-1]["split"] = "holdout"
            study = dict(source="synthetic tail",kind="synthetic",photon_anchor_nm=532,
                         mixture_axes=[[1,0,0],[-1,0,0]],offsets_nm=offsets,simultaneous=True,
                         independent_dark_free=True,unsaturated=True,fixed_shape=True,
                         complete_support=False,frames=frames,
                         outside=dict(max_fraction=fraction,max_lambda_efficiency_nm=cap))
            result = measure(**inputs,spectrometer=study)
            audit = result["spectrum"]
            a,b = audit["holdout"][0]["share"]
            lo,hi = result["residual_W"]
            truth = (1-fraction)*core+fraction*line
            print(sign,cap,shares[-1],a,b,truth,lo,hi,result["status"])
            assert lo<=truth<=hi and a<=shares[-1]<=b
            assert audit["joint_outside_fraction"]==0
            assert audit["profile"]["missing_fraction"]==fraction
            if cap:
                decisions.append(b-a<=.05 and result["status"]==("above" if sign>0 else "below"))
            else:
                assert lo<=core<=hi
                if sign<0:
                    decisions.append(core<0<truth and result["status"]=="unresolved")
    assert all(decisions)

    # A visible tail could explain the asymmetry but a zero-tail witness
    # must fail when the core is constrained to be an ideal half splitter.
    pair = dict(gain_ratio=[1,1],efficiency_T=[[.5,.5]]*2,efficiency_C=[[.5,.5]]*2)
    control = dict(source="synthetic",kind="synthetic",offsets_nm=[-1,1],alpha=.05,
                   independent_dark_free=True,simultaneous=True,photon_anchor_nm=532,
                   fixed_shape=True,complete_support=False,unsaturated=True,
                   outside=dict(max_fraction=.05,max_lambda_efficiency_nm=630),
                   frames=[dict(pair,id="a",split="fit",T=500000,C=500000),
                           dict(pair,id="b",split="holdout",T=520000,C=480000)])
    conflict = compare(**control)
    assert conflict["status"]=="unresolved" and conflict["joint_masses"] is None
    assert compare(**dict(control,outside=None))["status"]=="unresolved"
    assert compare(**dict(control,outside=None,complete_support=True))["status"]=="holdout_mismatch"
    dark = dict(id="blocked",duration_ratio=10,T=0,C=0)
    assert compare(**dict(control,dark=dark,stable_poisson_dark=True,
                          independent_dark_free=False))["status"]=="unresolved"
