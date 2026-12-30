"""Signed lower bounds with known generating calibration on synthetic data."""
from itertools import product
from slit_visible_joint import np,run,groups,DRIVES,RATIOS,COMMANDS,quadrature,GAIN
from os_photonics import solve
from os_photonics.slit_family import _basis
from os_photonics.slit_common import _bound


def boxes(study,n):
    """Cover square cells of the index disk by circumscribed disks."""
    delta = study["index_radius"]
    jobs = []
    for i,j,k in product(range(n),repeat=3):
        a,b = (2*j+1-n),(2*k+1-n)
        if max(0,abs(a)-1)**2+max(0,abs(b)-1)**2>n*n:
            continue
        r = study["radius_nm"]+(2*i+1-n)*study["radius_error_nm"]/n
        index = complex(*study["n"])+delta*complex(a,b)/n
        region = dict(radius_error_nm=study["radius_error_nm"]/n+1e-12,
                      index_radius=delta*(1 if n==1 else np.sqrt(2))/n+1e-14)
        jobs.append(dict(task="mie",wavelength_nm=532,radius_nm=r,n=[index.real,index.imag],
                         coefficient_range=region,max_order=12,counter=dict(amplitude=[0,1]),
                         force_irradiance_W_m2=1000))
    for item in solve(jobs):
        report = item["result"]["standing"]["coefficient_range"]
        assert report["status"]=="bounded"
        yield report


def operators(data):
    """Each row holds the linear map from a_l and b_l to its complex amplitude."""
    parity = (-1.)**np.arange(13)
    modes = np.zeros((2,13,24))
    for i,pair in enumerate(_basis(12)):
        for j in (0,1):
            for k in (0,1):
                mode = pair[k^j]
                modes[j,:len(mode),2*i+k] = mode
    rev = 1+np.array(DRIVES)[:,None,None,None]*np.array([1,-1])[:,None]*parity
    visible = np.einsum("aijk,jkl->aijl",data["B"]*rev,modes)
    ends = np.array([np.ones(13),parity])
    poles = (ends*rev[:,0,0,None,:])@modes[0]
    t,w = quadrature(48)
    w = w/w.sum()
    def shifted(center,half):
        angles = np.array([theta for q,theta in COMMANDS])[:,None]+.5*t+center
        angle = np.deg2rad(angles[...,None])*np.arange(13)
        size = np.deg2rad(half)*np.arange(13)
        factor = 1+np.array(RATIOS)[:,None]*parity
        def average(values):
            return (values*w[None,:,None]).sum(axis=1)
        A = average(np.cos(angle))*factor
        D = average(-np.sin(angle))*size*factor
        E = abs(factor)*(size*size/2)*sum(abs(w))
        return A@modes[0],D@modes[0],E@abs(modes[0])
    return shifted,visible,poles


def support(data,report,ops,count):
    terms = [t[k] for t in report["terms"] for k in ("a","b")]
    M = np.array([[complex(*row[k]) for k in ("center","radius","index")] for row in terms])
    error = np.array([row["error"] for row in terms])
    peak = abs(M).sum(axis=1)+error
    def planes(index,A,mass,target,D=None,E=None):
        c,r,d = (A@M).reshape(-1,3).T
        y = target.ravel()
        width = (abs(A)@error+mass*report["amplitude_tail"]).ravel()
        drift = np.zeros_like(c)
        if D is not None:
            drift = D@M[:,0]
            width += abs(D)@(abs(M[:,1:]).sum(axis=1)+error)+E@peak
        if index==2:
            gain = -.001*y
        else:
            gain = .001*c
            width += .001*(abs(r)+abs(d)+abs(drift)+width)
        # For the poles the model discrepancy is multiplied by the gain.
        width += .0001001*(1.001 if index==1 else 1.)
        rows = []
        for i,delta in enumerate(data["residual"][index].ravel()):
            w = delta.conjugate()/abs(delta) if abs(delta) else 1.
            for v in (w,1j*w,-w,-1j*w):
                rows.append((float((v*(y[i]-c[i])).real-abs(v)*width[i]),float((v*r[i]).real),
                             v*d[i],(str(index),v*gain[i]),("angle",float((v*drift[i]).real))))
        return rows
    shifted,V,P = ops
    growth = (1+abs(np.array(DRIVES)))
    polar = planes(1,P,growth[:,None],data["poles"])
    visible = planes(2,V,data["mass"]*growth[:,None,None],data["measured"])
    def score(rows):
        return _bound(rows,32)["signed_lower"]
    first = score(visible)
    second,third = [],[]
    for i in range(count):
        A,D,E = shifted((2*i+1-count)*.1/count,.1/count)
        cycle = planes(0,A,(1+abs(np.array(RATIOS)))*2,data["cycle"],D,E)
        second.append(score(visible+cycle))
        third.append(score(visible+cycle+polar))
    return first,min(second),min(third)


def study():
    records = {}
    for g,N,batch,case in groups():
        records.setdefault(g,[]).append(case)
    values = [run(g,cases,export=True) for g,cases in records.items()]
    ops = operators(values[0])
    reference = values[1]
    assert list(records)==[.001,0]
    nominal = next(boxes(reference["study"],1))
    coefficients = np.array([complex(*t[k]["center"]) for t in nominal["terms"] for k in ("a","b")])
    shifted,V,P = ops
    A,_,_ = shifted(0,0)
    mismatch = [abs(A@coefficients-reference["cycle"]).max(),
                abs(V@coefficients-GAIN*reference["measured"]).max(),
                abs(P@coefficients-reference["poles"]).max()]
    print("nominal operator errors",mismatch)
    assert max(mismatch)<1e-9
    for n,count in ((1,1),(2,1),(2,4)):
        reports = list(boxes(values[0]["study"],n))
        for g,data in zip(records,values):
            results = np.array([support(data,r,ops,count) for r in reports])
            print(g,n,count,len(reports),results.min(axis=0),(results>0).sum(axis=0))


if __name__=="__main__":
    study()
