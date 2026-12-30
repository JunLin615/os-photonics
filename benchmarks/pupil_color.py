"""Two orderings with equal integrated Stokes, issue #7 comment 8223554415."""
from numpy.polynomial.legendre import leggauss
from os_photonics.pupil_color import solve
from pupil_analyzer import design, matrix, frame, config, assessment
from os_photonics.pupil_stokes import SharedMonitor

target = dict(design,target=[dict(u=[.76,.762],v=[-.001,.001],incident_W=1)])
names = SharedMonitor(**target).recipe()["codes"]
pilot = {k:v for k,v in config.items() if k!="alpha"}
pilot["frames"] = [frame("clear",2000000,1)]+[frame(key,1000000,.95) for key in names]
settings = dict(assessment,shift_u=[-.0001,.0001],shift_v=[-.0001,.0001])
args = dict(alpha=.05,design=target,observation=pilot,assessment=settings,common_geometry=True)
offsets = [-7,-6,6,7]
filters = [[.9,.9,.1,.1],[.05,.95,.95,.05],[.1,.9,.1,.9],[.9,.9,.1,.1]]
x,w = leggauss(12)
a,r = leggauss(6)


def simulate(sign):
    t,c = [0.]*4,[0.]*4
    flux = 0.
    for i in (0,2):
        q = sign if i==0 else -sign
        for z,weight in zip(x,w):
            y = (1+float(z))/2
            wl = 532+offsets[i]+y
            power = float(weight)/2*((1-y) if i==0 else y)
            photons = power*wl/532
            for k,curve in enumerate(filters):
                response = (1-y)*curve[i]+y*curve[i+1]
                t[k] += photons*response*((1+q)/2 if k==3 else 1)
                c[k] += photons*(response*(1-q)/2 if k==3 else 1-response)
            for du,wx in zip(a,r):
                for dv,wy in zip(a,r):
                    u,v = .761+.001*du,.001*dv
                    h = u*u+v*v
                    p = (1+q*(u*u-v*v)/h)/2
                    flux += wx*wy/4*power*(p*matrix(wl,1,h,"p")+(1-p)*matrix(wl,1,h,"s"))
    rows = []
    for k,curve in enumerate(filters):
        row = dict(id=str(k),T=round(t[k]*1e6),C=round(c[k]*1e6),gain_ratio=[1,1],
                   efficiency_T=[[p,p] for p in curve],split="fit" if k<3 else "holdout")
        if k==3:
            row.update(analyzer_quv=[1,0,0],efficiency_C=row["efficiency_T"])
        else:
            row.update(efficiency_C=[[round(1-p,2)]*2 for p in curve])
        rows.append(row)
    study = dict(source="synthetic spectral Stokes",kind="synthetic",photon_anchor_nm=532,
                 basis_stokes=[[q,0,0] for q in (sign,sign,-sign,-sign)],offsets_nm=offsets,
                 simultaneous=True,independent_dark_free=True,unsaturated=True,
                 fixed_shape=True,complete_support=True,frames=rows)
    return study,t[-1]/(t[-1]+c[-1]),.95*(flux-.04)


if __name__ == "__main__":
    profiles = []
    for sign in (1,-1):
        study,share,value = simulate(sign)
        r1 = solve(**args,spectrometer=study)
        reversed_axes = [[-q,0,0] for q,_,_ in study["basis_stokes"]]
        bad = solve(**args,spectrometer=dict(study,basis_stokes=reversed_axes))
        assert r1["status"]==("below" if sign==1 else "above")
        profiles.append(r1["spectrum"]["profile"])
        predicted = r1["spectrum"]["holdout"][0]["share"]
        print(sign,share,predicted,value,r1["residual_W"],r1["status"],bad["status"])
        assert predicted[0] <= share <= predicted[1] and predicted[1]-predicted[0]<=.05
        assert bad["status"]=="holdout_mismatch" and bad["spectrum"]["profile"]==profiles[-1]
        assert r1["residual_W"][0] <= value <= r1["residual_W"][1]
    assert profiles[0]==profiles[1]
