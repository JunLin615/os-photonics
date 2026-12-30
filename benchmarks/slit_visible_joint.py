"""Joint synthetic replay of 4 cycle, 8 pole and 72 integrated complex fields."""
from slit_visible_witness import (np,minimize,profile,integrate,DRIVES,GAIN,visible,
                                  predict,reference,raw,groups)
from slit_uniform import fields,OPTICS,BEAMS,RATIOS,COMMANDS,quadrature,counts


def run(g,cases,export=False):
    case = cases[0]
    family = case["family"]
    study = family["slit"]["receiver"]["study"]
    m,y,truth,energy = fields(OPTICS,g,48,beams=BEAMS)
    cycle = y/m[0]
    angles = np.array([row["angle_deg"] for row in case["direct"][0]["readings"]])
    j,k = np.indices((len(angles),2))
    _,actual = profile(angles)
    weights = actual[:,None,:]*(1+.002*np.cos(.51*j+.77*k))[:,:,None]*np.exp(
        .003j*np.sin(.87*j+.42*k))[:,:,None]
    measured = np.array([integrate(angles,weights,.35,142.08,g,q,16,24) for q in DRIVES])/GAIN
    def endpoints(r,n,gradient):
        return np.array([reference(532,r,gradient,counter=q,order=16,mean=n,
                                  angles_deg=[0,180])["amplitude"][:,0] for q in DRIVES])
    base = 1.5+.01j
    poles = endpoints(142.08,base,g)

    # Exact interpolation of order 12 cosine series speeds the search.
    roots = 180*(np.arange(13)+.5)/13
    def modes(theta):
        return np.cos(np.deg2rad(theta)[...,None]*np.arange(13))
    transform = np.linalg.inv(modes(roots))
    u,w = np.polynomial.legendre.leggauss(16)
    t = angles[:,None,None]+.5*(np.array([-.75,-.25,.25,.75])[:,None]+u/4)
    B = np.einsum("ijum,ikj,u->ikm",modes(t),weights,(1+.35j*u)*w/2)
    parity = (-1.)**np.arange(13)
    rev = 1+np.array(DRIVES)[:,None,None,None]*np.array([1,-1])[:,None]*parity
    t,w = quadrature(16)
    rows = np.array([theta for q,theta in COMMANDS])[:,None]+.5*t
    def unpack(v):
        return (142.08+.02*v[0],base+complex(*v[1:3])*study["index_radius"],
                1+.001*complex(*v[3:5]),.1*v[5],1+.001*complex(*v[6:8]),1+.001*complex(*v[8:10]))
    def model(v):
        r,n,h,a,b,c = unpack(v)
        terms = np.stack([transform@predict(532,r,n,12,roots[:,None],np.zeros(13),[1],channel=key)
                          for key in ("S1","S2")])
        data = ((B*rev)*terms).sum(axis=-1)
        poles_out = (terms[0]*rev[:,0,0])@modes(np.array([0,180])).T
        A = (modes(rows+a)*(w/w.sum())[None,:,None]).sum(axis=1)
        slit = h*(A*(1+np.array(RATIOS)[:,None]*parity))@terms[0]
        return slit,poles_out,data
    def errors(v,results):
        r,n,h,a,b,c = unpack(v)
        slit,p,data = results
        return [cycle-slit,poles/b-p,c*measured-data]
    def slack(v):
        e = np.concatenate([abs(x).ravel() for x in errors(v,model(v))])
        return np.r_[[1-v[i:i+2]@v[i:i+2] for i in (1,3,6,8)],v[10]-1e4*e]
    start = np.zeros(11)
    start[10] = 10
    fit = minimize(lambda v:v[10],start,method="SLSQP",bounds=[(-1,1)]*10+[(0,None)],
                   constraints=[dict(type="ineq",fun=slack)],options=dict(maxiter=150,ftol=1e-8))
    v = fit.x.copy()
    for i in (1,3,6,8):
        v[i:i+2] /= max(1.,np.linalg.norm(v[i:i+2]))
    v[:10] *= 1-1e-8
    r,n,h,a,b,c = unpack(v)
    x,U = quadrature(48)
    check = np.array([h*(reference(532,r,0,counter=q,order=16,mean=n,
                      angles_deg=angle+a+.5*x)["amplitude"][:,0]@U/U.sum())
                      for (_,angle),q in zip(COMMANDS,RATIOS)])
    controls = check,endpoints(r,n,0),visible(angles,weights,r,n,16,24,True)
    gap = max(abs(x-y).max() for x,y in zip(controls,model(v)))
    residual = errors(v,controls)
    if export:
        return dict(study=study,cycle=cycle,measured=measured,poles=poles,B=B,
                    mass=np.sum(abs(weights),axis=-1)*np.sqrt(1+.35**2),residual=residual)
    peaks = [float(abs(e).max()) for e in residual]
    legal = (abs(r-142.08)<=.02 and abs(n-base)<=study["index_radius"] and abs(a)<=.1
             and max(abs(z-1) for z in (h,b,c))<=.001)
    held = counts(family,(check+residual[0])*m[0],energy)
    calibrated = [raw(row["direct"],weights,(controls[2]+residual[2])/c) for row in cases]
    high = max(peaks)+study["margin"]
    force = reference(532,r,0,counter=DRIVES[0],order=16,mean=n)["force"]
    print(g,fit.success,unpack(v),legal,held,calibrated,truth,force,gap,peaks,high,
          bool(legal and gap<1e-9 and high<=study["error"] and
               all(x==y for x,y in [held,*calibrated])))


if __name__=="__main__":
    records = {}
    for g,N,batch,case in groups():
        records.setdefault(g,[]).append(case)
    for g,cases in records.items():
        run(g,cases)
