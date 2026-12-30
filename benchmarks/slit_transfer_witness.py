"""Search for one uniform sphere fitting the calibrated synthetic cycle and poles."""
from scipy.optimize import minimize
from slit_uniform import np,fields,BEAMS,OPTICS,RATIOS,COMMANDS,quadrature,reference,predict,counts,challenge


def poles(pair,drives):
    """Rows of S1(0),S1(180), with fixed lab basis."""
    return np.asarray(pair)+np.asarray(drives)[:,None]*np.asarray(pair)[::-1]


def trial(g,minimal=False):
    case,z,force = challenge(False,first_gradient=g)
    study = case["slit"]["receiver"]["study"]
    drives = [z,-z,.6+.3j,-.4-.6j]
    m,y,_,energy = fields(OPTICS,g,48,beams=BEAMS)
    observed = y/m[0]
    def independent(r,n,gradient,q):
        return reference(532,r,gradient,counter=q,order=16,mean=n,angles_deg=[0,180])["amplitude"][:,0]
    base = 1.5+.01j
    target = np.array([independent(142.08,base,g,q) for q in drives])
    t,fit_weight = quadrature(16)
    angles = np.array([angle for _,angle in COMMANDS])[:,None]+.5*t
    def unpack(v):
        return (142.08+.02*v[0],base+complex(*v[1:3])*study["index_radius"],
                1+.001*complex(*v[3:5]),v[5]*.1,1+.001*complex(*v[6:8]))
    def evaluate(v):
        r,n,h,a,b = unpack(v)
        slit = h*predict(532,r,n,12,angles+a,RATIOS,fit_weight)
        single = predict(532,r,n,12,[[0],[180]],[0,0],[1])
        return slit,single
    def errors(v):
        slit,single = evaluate(v)
        return 1e4*np.r_[abs(observed-slit),abs(target/unpack(v)[4]-poles(single,drives)).ravel()]
    def slack(v):
        return np.r_[1-v[1:3]@v[1:3],1-v[3:5]@v[3:5],1-v[6:8]@v[6:8],v[8]-errors(v)]
    start = np.zeros(9)
    start[8] = max(errors(start))
    proposal = minimize(lambda v:v[8],start,method="SLSQP",bounds=[(-1,1)]*8+[(0,None)],
                        constraints=[dict(type="ineq",fun=slack)],options=dict(maxiter=100,ftol=1e-8))
    if minimal:
        def feasible(v):
            return np.r_[slack(v)[:3],.998-errors(v)]
        proposal = minimize(lambda v:v[6:8]@v[6:8],proposal.x,method="SLSQP",
                            bounds=[(-1,1)]*8+[(0,None)],
                            constraints=[dict(type="ineq",fun=feasible)],
                            options=dict(maxiter=120,ftol=1e-9))
    v = proposal.x.copy()
    for i in (1,3,6):
        v[i:i+2] /= max(1.,np.linalg.norm(v[i:i+2]))
    v[:8] *= 1-1e-8
    r,n,h,a,b = unpack(v)
    t,w = quadrature(48)
    checked = np.array([h*(reference(532,r,0,counter=q,order=16,mean=n,
                          angles_deg=angle+a+.5*t)["amplitude"][:,0]@w/w.sum())
                        for (_,angle),q in zip(COMMANDS,RATIOS)])
    separate = np.array([independent(r,n,0,q) for q in drives])
    single = independent(r,n,0,0.)
    closed,one = evaluate(v)
    gap = max(abs(closed-checked).max(),abs(poles(one,drives)-separate).max())
    cycle = observed-checked
    direct = target/b-separate
    pair = independent(142.08,base,g,0)/b-single
    joint = poles(pair,drives)
    difference = abs(joint-direct).max()
    legal = (abs(r-142.08)<=.02 and abs(n-base)<=study["index_radius"] and abs(a)<=.1
             and max(abs(h-1),abs(b-1))<=.001)
    high = max(abs(cycle).max(),abs(direct).max(),abs(joint).max())+study["margin"]
    passed,total = counts(case,(checked+cycle)*m[0],energy)
    fit = reference(532,r,0,counter=z,order=16,mean=n)["force"]
    if minimal:
        ok = bool(legal and passed==total and max(gap,difference)<1e-9 and high<=study["error"])
        return dict(converged=bool(proposal.success),valid=ok,worst=high,
                    candidate=unpack(v),radius=abs(b-1) if ok else None)
    print(g,proposal.success,unpack(v),legal,passed,total,force,fit)
    print(abs(cycle),abs(direct).ravel(),pair,gap,difference,high,
          bool(legal and passed==total and max(gap,difference)<1e-9 and high<=study["error"]))


if __name__=="__main__":
    trial(.001)
    trial(0.)
