"""Joint synthetic replay of 4 cycle, 8 pole and 72 integrated complex fields."""
from slit_visible_witness import (np,minimize,profile,integrate,DRIVES,GAIN,visible,
                                  predict,reference,raw,groups)
from slit_uniform import fields,OPTICS,BEAMS,RATIOS,COMMANDS,quadrature,counts


def run(g,cases,export=False,drive_radius=0.,frozen=False,visible_alpha=.025,shared=False,
        return_replay=False):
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
    if shared:
        from slit_annular_witness import audit
        from slit_pole_ports import gradient as slope
        visible_alpha = .0125
    def endpoints(r,n,gradient):
        if shared:
            theta,W = annular_grid(24)
            return np.array([(reference(532,r,gradient,counter=q,order=16,mean=n,
                               angles_deg=theta.ravel())["amplitude"][:,0].reshape(theta.shape)*W).sum(axis=1)
                             for q in DRIVES])
        return np.array([reference(532,r,gradient,counter=q,order=16,mean=n,
                                  angles_deg=[0,180])["amplitude"][:,0] for q in DRIVES])
    def annular_grid(size):
        u,w = np.polynomial.legendre.leggauss(size)
        a,b = np.cos(np.deg2rad([4.,10.]))
        x = (a+b+(a-b)*u)/2
        W = np.array([1+slope(j)*u+.11j*(3*u*u-1)/2 for j in (0,1)])
        return np.rad2deg(np.arccos([x,-x])),W*w/2
    base = 1.5+.01j
    poles = endpoints(142.08,base,g)

    # Exact interpolation of order 12 cosine series speeds the search.
    roots = 180*(np.arange(13)+.5)/13
    def modes(theta):
        return np.cos(np.deg2rad(theta)[...,None]*np.arange(13))
    transform = np.linalg.inv(modes(roots))
    operator = modes(np.array([0,180]))
    if shared:
        theta,W = annular_grid(16)
        operator = (modes(theta)*W[...,None]).sum(axis=1)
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
    def beams(v):
        result = BEAMS.copy()
        if drive_radius:
            for q,i in zip((-1j,1,-1),(11,13,15)):
                result[q] *= 1+drive_radius*complex(*v[i:i+2])
        return result
    def ratios(v):
        values = beams(v)
        return np.array([z*values[z] for z,angle in COMMANDS])
    def model(v):
        r,n,h,a,b,c = unpack(v)
        terms = np.stack([transform@predict(532,r,n,12,roots[:,None],np.zeros(13),[1],channel=key)
                          for key in ("S1","S2")])
        data = ((B*rev)*terms).sum(axis=-1)
        poles_out = (terms[0]*rev[:,0,0])@operator.T
        A = (modes(rows+a)*(w/w.sum())[None,:,None]).sum(axis=1)
        slit = h*(A*(1+ratios(v)[:,None]*parity))@terms[0]
        return slit,poles_out,data
    def errors(v,results):
        r,n,h,a,b,c = unpack(v)
        slit,p,data = results
        return [cycle-slit,(c*poles if shared else poles/b)-p,c*measured-data]
    pairs = (1,3,6,8,11,13,15) if drive_radius else (1,3,6,8)
    def slack(v):
        e = np.concatenate([abs(x).ravel() for x in errors(v,model(v))])
        return np.r_[[1-v[i:i+2]@v[i:i+2] for i in pairs],v[10]-1e4*e]
    start = np.zeros(17 if drive_radius else 11)
    start[10] = 10
    if frozen and not g:
        v = start.copy()
        if not shared:
            v[8:10] = [(GAIN.real-1)/.001,GAIN.imag/.001]
    elif frozen:
        assert g==.001 and drive_radius==2e-5
        v = start.copy()
        v[0] = .99999999
        v[5] = -.029511536064916154
        def store(i,value):
            v[i:i+2] = [value.real,value.imag]
        store(1,(1.500011353667883+.010032754932892525j-base)/study["index_radius"])
        store(3,(.9995013414609839-.0003412049692990935j-1)/.001)
        store(6,(.9995206244637512-.0003515683937007233j-1)/.001)
        store(8,(1.000499857554043+.0003994622701961923j-1)/.001)
        changed = [1.0002043690009028+.0002991174425989877j,
                   .9997870706723792+.000433895256769826j,
                   1.0001048700480257-.0002075777733014749j]
        for q,i,value in zip((-1j,1,-1),(11,13,15),changed):
            store(i,(value/BEAMS[q]-1)/drive_radius)
    else:
        fit = minimize(lambda v:v[10],start,method="SLSQP",bounds=[(-1,1)]*10+[(0,None)]+[(-1,1)]*(len(start)-11),
                       constraints=[dict(type="ineq",fun=slack)],options=dict(maxiter=150,ftol=1e-8))
        v = fit.x.copy()
        for i in pairs:
            v[i:i+2] /= max(1.,np.linalg.norm(v[i:i+2]))
        v *= 1-1e-8
    r,n,h,a,b,c = unpack(v)
    x,U = quadrature(48)
    check = np.array([h*(reference(532,r,0,counter=q,order=16,mean=n,
                      angles_deg=angle+a+.5*x)["amplitude"][:,0]@U/U.sum())
                      for (_,angle),q in zip(COMMANDS,ratios(v))])
    controls = check,endpoints(r,n,0),visible(angles,weights,r,n,16,24,True)
    gap = max(abs(x-y).max() for x,y in zip(controls,model(v)))
    residual = errors(v,controls)
    if export:
        return dict(study=study,cycle=cycle,measured=measured,poles=poles,B=B,
                    finite=shared,endpoint_operator=operator,drive_radius=drive_radius,
                    mass=np.sum(abs(weights),axis=-1)*np.sqrt(1+.35**2),residual=residual)
    peaks = [float(abs(e).max()) for e in residual]
    legal = (abs(r-142.08)<=.02 and abs(n-base)<=study["index_radius"] and abs(a)<=.1
             and max(abs(z-1) for z in (h,b,c))<=.001)
    if return_replay:
        return dict(r=r,n=n,cycle_gain=h,offset_deg=a,transfer=b,visible_gain=c,
                    measured=measured,visible=controls[2],gap=gap,weights=weights,legal=legal,
                    signals=(check+residual[0])*m[0],beams=beams(v),energy=energy,
                    cycle_residual=residual[0])
    held = counts(family,(check+residual[0])*m[0],energy,beams(v))
    calibrated = [raw(row["direct"],weights,(controls[2]+residual[2])/c,alpha=visible_alpha) for row in cases]
    if shared:
        from os_photonics.slit_fixed_gain import check as fixed
        from slit_shared_detector import point
        def rows_for(target,model):
            return [dict(measured=point(t),model=point(x),error=.0000999)
                    for t,x in zip(target.ravel(),model.ravel())]
        rows = rows_for(measured,controls[2])+rows_for(poles,controls[1])
        disk = fixed(source="synthetic",readings=rows,radius=.001)
        disk.pop("radical",None)
        coverage = [audit(row["direct"],(controls[1]+residual[1])/c) for row in cases]
        print("annuli",coverage,disk)
        legal &= all(x==y for x,y in coverage) and disk["status"]=="compatible"
    high = max(peaks)+study["margin"]
    force = reference(532,r,0,counter=DRIVES[0],order=16,mean=n)["force"]
    if drive_radius:
        from os_photonics.slit_counter import cycle as read
        report = read(**family)
        changed = beams(v)
        scores = []
        for q,label in ((1j,"+i"),(-1j,"-i"),(1,"+1"),(-1,"-1")):
            disk = report["monitors"][label]
            scores.append(float(abs(changed[q]-complex(*disk["center"]))/disk["radius"]))
        shift = max(abs(changed[q]/BEAMS[q]-1) for q in BEAMS)
        print("monitors",drive_radius,changed,shift,scores)
        legal &= shift<=drive_radius and max(scores)<=1
    valid = bool(legal and gap<1e-9 and high<=study["error"] and
                 all(x==y for x,y in [held,*calibrated]))
    print(g,"frozen" if frozen else fit.success,unpack(v),legal,held,calibrated,truth,force,gap,peaks,high,valid)
    return valid,r,n,b


if __name__=="__main__":
    records = {}
    for g,N,batch,case in groups():
        records.setdefault(g,[]).append(case)
    import sys
    for g,cases in records.items():
        if "--shared" in sys.argv:
            for delta in (0.,2e-5):
                run(g,cases,drive_radius=delta,frozen=not g,shared=True)
        elif "--frozen" in sys.argv:
            if g:
                run(g,cases,drive_radius=2e-5,frozen=True)
        elif "--drive" in sys.argv:
            for delta in (4e-6,1e-5,2e-5):
                run(g,cases,drive_radius=delta)
        else:
            run(g,cases)
