"""Same LP projection and data, two different analytic remainder estimates."""
from slit_solve import study
from os_photonics.slit_family import bound
from os_photonics.slit_solve import compare


def challenge(wave):
    pairs = [dict(counter=[0,s],angle_deg=t) for s in (1,-1) for t in range(15,166,15)]
    q = study(wave,.001,pairs)
    shared = {str(i):"common" for i in range(len(pairs))}
    for link in ("gain_links","offset_links"):
        test = dict(q,**{link:shared})
        r = compare(study=test)
        weighted = [dict(row,weight=w) for row,w in zip(test["readings"],r["weights"])]
        new = bound(**dict(test,readings=weighted,correlated=True))
        assert r["projection"]["lower"]<=new["lower"]<=r["check"]["upper"]
        print(wave,link,r["projection"]["lower"],new["lower"],r["check"]["upper"],
              new["cost"]["remainder"],flush=True)


def sample():
    """Independent 455 nm sample of signed nonlinear remainder, with component drift."""
    import numpy as np
    from radial_reference import reference
    from os_photonics.slit_family import _coefficients, _field
    pairs = [dict(counter=[0,s],angle_deg=t) for s in (1,-1) for t in range(15,166,15)]
    q = study(455,.001,pairs)
    q["gain_links"] = {str(i):"common" for i in range(len(pairs))}
    r = compare(study=q,correlated=True)
    weights = np.array([complex(*w) for w in r["weights"]])
    weights /= abs(weights).sum()
    report = _coefficients(455,142.08,[1.5,.01],12,.02,q["index_radius"])
    forms = np.array([_field(report,complex(*row["counter"]),row["angle_deg"],
                             int(row["channel"]=="S2"),.5,.10002,.001)[:5]
                      for row in q["readings"]])
    nodes,gauss = np.polynomial.legendre.leggauss(24)
    t = np.array([row["angle_deg"] for row in q["readings"]])
    z = np.array([complex(*row["counter"]) for row in q["readings"]])
    j = np.arange(len(t))%2
    rng = np.random.default_rng(455)
    high = -np.inf
    for side,u in ((1,1),(-1,1j),(1,-1),(-1,-1j)):
        p = rng.choice([-1,1],size=(8,len(pairs))).repeat(2,axis=1)
        shifts = .1*p+.00002*rng.choice([-1,1],size=p.shape)
        pts = (t+shifts)[:,:,None]+.5*nodes
        ref = reference(455,142.08+.02*side,0,counter=0,order=15,
                        mean=1.5+.01j+q["index_radius"]*u,
                        angles_deg=np.stack([pts,180-pts]).ravel())
        raw = ref["amplitude"].reshape(2,8,len(t),24,2)
        direct,back = np.einsum("ijklm,l->ijkm",raw,gauss/2)
        actual = direct[:,np.arange(len(t)),j]+z*(-1)**j*back[:,np.arange(len(t)),j]
        c,b,d,a,g = forms.T
        for v in (1,-1,1j,-1j):
            linear = c+b*side+d*u+a*shifts/.10002+g*v
            projected = (((1+.001*v)*actual-linear)@weights).real
            if not np.all(projected<=r["projection"]["cost"]["remainder"]):
                raise ArithmeticError("signed remainder escaped")
            high = max(high,projected.max())
    print("455 nm sampled maximum",high,"bound",r["projection"]["cost"]["remainder"])


if __name__=="__main__":
    import sys
    if sys.argv[1:]==["--sample"]:
        sample()
    else:
        for wave in (450,455,460):
            challenge(wave)
