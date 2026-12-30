"""Same integrated photon and power polarization, issue #7 comment 8223720006."""
from math import degrees, asin, sqrt
from numpy.polynomial.legendre import leggauss
from os_photonics import solve
from os_photonics.pupil_color import solve as measure
from pupil_color import args, target

design = dict(target,target=[dict(u=[.734,.736], v=[-.001,.001], incident_W=1)],
              tiles=[2,2],angle_panels=4)
inputs = dict(args, design=design, segments=8)
offsets = [-24,-8,8,24]
heights = [2,1,1,2]
filters = [[.9 if i==j else .1 for i in range(4)] for j in range(4)]
filters += [[1]*4,[.9,.1,.1,.9],[.95,.1,.25,.7]]


def samples(n,sign):
    x,w = leggauss(n)
    for i in range(3):
        for t,r in zip(x,w):
            y = (1+float(t))/2
            a,b = (1-y)*heights[i], y*heights[i+1]
            # The four basis signs alternate between outer and inner.
            q = sign*(a*(1 if i==0 else -1)+b*(1 if i==2 else -1))/(a+b)
            yield 532+offsets[i]+16*y, float(r)*(a+b)/8, q, i, y


def oracle(n,m):
    x,w = leggauss(m)
    requests,weights = [],[]
    values = [0.,0.]
    def consume():
        for row,(a,b) in zip(solve(requests),weights):
            values[0] += a*row["result"]["T"]
            values[1] += b*row["result"]["T"]
        requests.clear()
        weights.clear()
    for wl,mass,q,_,_ in samples(n,1):
        for i,a in zip(x,w):
            for j,b in zip(x,w):
                u,v = .735+.001*i,.001*j
                h = u*u+v*v
                projection = q*(u*u-v*v)/h
                for pol,d in (("p",projection),("s",-projection)):
                    power = mass*float(a*b)/8
                    weights.append((power*(1+d),power*(1-d)))
                    requests.append(dict(design["stack"],task="film",angle_deg=degrees(asin(sqrt(h))),
                                         wavelength_nm=wl,polarization=pol))
                    if len(requests)==256:
                        consume()
    if requests:
        consume()
    return [.95*(v-.04) for v in values]


def simulate(sign, rng=None, line_fraction=0):
    rows,shares = [],[]
    for k,curve in enumerate(filters):
        t = c = 0.
        for wl,mass,q,i,y in samples(16,sign):
            p = mass*wl/532
            eff = curve[i]*(1-y)+curve[i+1]*y
            t += p*(eff if k<4 else eff*(1+q)/2)
            c += p*(1-eff if k<4 else eff*(1-q)/2)
        t = (1-line_fraction)*t + line_fraction*630/532*.1
        c = (1-line_fraction)*c + line_fraction*630/532*.2
        row = dict(id=str(k),split="fit",T=round(t*1e6),C=round(c*1e6),gain_ratio=[1,1],
                   efficiency_T=[[v,v] for v in curve])
        if k<4:
            row["efficiency_C"] = [[round(1-v,2)]*2 for v in curve]
        else:
            row.update(analyzer_quv=[1,0,0],efficiency_C=row["efficiency_T"])
        if rng is not None:
            row.update(T=int(rng.poisson(200000+t*1e6)),C=int(rng.poisson(40000+c*1e6)))
        rows.append(row)
        shares.append(t/(t+c))
    return rows,shares


if __name__=="__main__":
    coarse,fine = oracle(8,3),oracle(16,5)
    print("Reference",coarse,fine)
    assert max(abs(a-b) for a,b in zip(coarse,fine)) < 1e-10
    common = simulate(1)[0][:5]
    for sign,value in zip((1,-1),fine):
        frames,shares = simulate(sign)
        assert common==frames[:5]
        assert abs(sum(m*q for _,m,q,_,_ in samples(16,sign))) < 1e-13
        assert abs(shares[4]-.5) < 1e-13
        for k in (5,6):
            study = dict(source="synthetic wing polarization",kind="synthetic",photon_anchor_nm=532,
                         mixture_axes=[[1,0,0],[-1,0,0]],offsets_nm=offsets,simultaneous=True,
                         independent_dark_free=True,unsaturated=True,fixed_shape=True,
                         complete_support=True,frames=frames[:k]+[dict(frames[k],split="holdout")])
            out = measure(**inputs,spectrometer=study)
            low,high = out["residual_W"]
            share = out["spectrum"]["holdout"][0]["share"]
            print(sign,k,shares[k],share,low,high,out["status"],len(out["vertex_residual_W"]))
            assert share[0]<=shares[k]<=share[1]
            assert low<=value<=high

            assert out["spectrum"]["status"]=="not_excluded"
            if k==5:
                assert low<=min(fine) and high>=max(fine)
            else:
                assert share[1]-share[0] <= .05
                assert out["status"]==("above" if sign>0 else "below")
