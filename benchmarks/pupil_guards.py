"""Blind spectral support and three independent guard settings, #7 comment 8223991010."""
import numpy as np
from scipy.optimize import linprog
from pupil_outside import inputs, offsets, oracle, residual, simulate
from os_photonics.pupil_guard import compare,solve


def check_fit(frames,report):
    # Independent primal LP with one signal and one reference response
    # contribution per band, not a ratio inequality in power weights.
    bounds = []
    for index,row in enumerate(frames[:2]):
        raw = report["counts"][row["id"]]
        nets = []
        for port in "TC":
            a,b = raw["on_means"][row["id"]][port]
            c,d = raw["dark_mean"][port]
            nets.append((max(0,a-d),b-c))
        (a,b),(c,d) = nets
        start = 3+index*6
        for j,band in enumerate(row["signal"]+row["reference"]):
            upper = np.zeros(15)
            upper[start+j] = 1
            upper[j%3] = -band[1]
            bounds.append(upper)
            lower = -upper
            lower[j%3] = band[0]
            bounds.append(lower)
        for t,r in ((-1,a/d),(1,-b/c)):
            line = np.zeros(15)
            line[start:start+3],line[start+3:start+6] = t,r
            bounds.append(line)
    equality = np.zeros((1,15))
    equality[0,:3] = 1
    for i,pair in enumerate(report["band_fractions"]):
        for sign,value in zip((1,-1),pair):
            target = np.zeros(15)
            target[i] = sign
            fit = linprog(target,A_ub=bounds,b_ub=np.zeros(len(bounds)),A_eq=equality,b_eq=[1])
            assert fit.success and abs(sign*fit.fun-value)<1e-8


rng = np.random.default_rng(7103)
frames,_ = simulate(-1)
frames[-1]["split"] = "holdout"
spec = dict(source="blind synthetic",kind="synthetic",photon_anchor_nm=532,
            mixture_axes=[[1,0,0],[-1,0,0]],offsets_nm=offsets,simultaneous=True,
            independent_dark_free=True,unsaturated=True,fixed_shape=True,
            complete_support=False,frames=frames)
core = oracle(16,5)[1]
for f in (.001,.01):
    rows = []
    for k,response in enumerate(([.0005,.8,0],[.0005,0,.7],[.0005,.3,.5])):
        ratio = (1-f)*response[0]+f*response[2]
        T,C,t,c = map(int,rng.poisson([1e7*ratio+300,1e7+500,3000,5000]))
        rows.append(dict(id=str(k),split="fit" if k<2 else "holdout",T=T,C=C,
                         dark=dict(id="off"+str(k),T=t,C=c,duration_ratio=10),
                         signal=[[.98*x,1.02*x] for x in response],reference=[[.99,1.01]]*3))
    guard = dict(source="synthetic",kind="synthetic",bands=["core","blue","red"],frames=rows,
                 simultaneous=True,independent_poisson=True,unsaturated=True,fixed_distribution=True)
    case = dict(inputs,spectrometer=spec,guard=guard,guard_risk=.01,
                blind_outside=True,same_distribution=True)
    result = solve(**case)
    witness = result["joint_power_fractions"]
    assert abs(sum(witness["core_components"]+witness["outside_bands"])-1)<1e-12
    report = result["guard"]
    check_fit(rows,report)
    a,b = report["holdout"][0]["ratio"]
    truth = (1-f)*core+f*residual(8)
    lo,hi = result["pupil"]["residual_W"]
    lower,upper = report["outside_fraction"]
    print(f,lower,upper,ratio,a,b,truth,lo,hi,result["status"])
    assert lower<=f<=upper and a<=ratio<=b and b-a<=.003
    assert lo<=truth<=hi and report["status"]=="not_excluded"
    assert f!=.001 or result["status"]=="below"
    corrupt = rows[:-1]+[dict(rows[-1],T=rows[-1]["T"]+100000)]
    bad = compare(**dict(guard,frames=corrupt),alpha=.01)
    assert bad["status"]=="holdout_mismatch" and bad["outside_fraction"]==[lower,upper]
    assert solve(**dict(case,same_distribution=False))["status"]=="unresolved"
    for i in (0,1):
        limited = solve(**dict(case,guard=dict(guard,frames=[rows[i],rows[-1]])))
        assert limited["guard"]["outside_fraction"][1]==1 and limited["status"]=="unresolved"
