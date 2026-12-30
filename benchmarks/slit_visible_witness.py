"""Replay the common cycle and pole candidate on both visible polarizations."""
from math import log
from scipy.optimize import minimize
from slit_common import groups
from slit_visible import np,profile,integrate,BEAMS
from slit_uniform import predict,reference
from os_photonics.count_limits import _mean_interval

ANCHOR = .87*np.exp(-.15j)
Z = 1j*BEAMS[1j]
DRIVES = [Z,-Z,.6+.3j,-.4-.6j]
GAIN = 1+8e-6*np.exp(1.1j)


def raw(scans,weights,measured,alpha=.025):
    means = []
    def frame(record,y):
        for pair,ref in zip(record["counts"],(1,1j,-1,-1j)):
            for c,s,d in zip(pair,(1,-1),(40,70)):
                means.append((c,record["events_per_unit"]*abs(y+s*ref)**2/2+d))
    def power(record,v):
        means.extend([(record["count"],v+80),(record["dark"],800)])
    bounds = np.array([2e-7,1e-4,1e-3])
    errors = .8*bounds*np.exp(1j*(.61+.83*np.arange(3)))
    u,w = np.polynomial.legendre.leggauss(6)
    t = np.array([-.75,-.25,.25,.75])[:,None]+u/4
    mask = np.stack([np.ones_like(t),t,(3*t*t-1)/2])+errors[:,None,None]
    moments = np.einsum("icj,mju,u->icm",weights,mask,(1+.35j*u)*w/2)
    energy = 4*np.sum(abs(weights)**2,axis=2)*(1+.35**2/3)
    for q,scan,data in zip(DRIVES,scans,measured):
        frame(scan["drive"]["forward"],ANCHOR)
        frame(scan["drive"]["reverse"],ANCHOR*q)
        for record,v in zip(scan["mask_monitor"]["frames"],bounds):
            power(record,1e16*(1+.8e-6)*(.8*v-4e-8)**2)
        for i,(row,pilot) in enumerate(zip(scan["readings"],scan["pilots"])):
            for j,key in enumerate(("S1","S2")):
                frame(row[key],data[i,j])
                for record,v in zip(pilot[key],moments[i,j]):
                    frame(record,v)
                power(pilot[key+"_power"],1e13*energy[i,j])
    passed = 0
    for c,mu in means:
        a,b = _mean_interval(c,log(2*len(means)/alpha))
        passed += int(a<=mu<=b)
    return passed,len(means)


def visible(angles,weights,r,n,order=12,size=16,ode=False):
    u,w = np.polynomial.legendre.leggauss(size)
    t = np.array(angles)[:,None,None]+.5*(np.array([-.75,-.25,.25,.75])[:,None]+u/4)
    B = weights[:,:,:,None]*((1+.35j*u)*w/2)
    data = []
    for q in DRIVES:
        if ode:
            ref = reference(532,r,0,counter=q,mean=n,order=order,angles_deg=t.ravel())
            y = ref["amplitude"].reshape(len(angles),4,size,2)
            data.append(np.einsum("ijuk,ikju->ik",y,B))
        else:
            rows = t.reshape(len(angles),-1)
            data.append(np.stack([predict(532,r,n,order,rows,[q]*len(rows),B[:,j].reshape(rows.shape),
                                          channel=key,normalize=False)
                                  for j,key in enumerate(("S1","S2"))],axis=1))
    return np.array(data)


def replay(case,g):
    scans = case["direct"]
    angles = [row["angle_deg"] for row in scans[0]["readings"]]
    j,k = np.indices((len(angles),2))
    _,actual = profile(angles)
    weights = actual[:,None,:]*(1+.002*np.cos(.51*j+.77*k))[:,:,None]*np.exp(
        .003j*np.sin(.87*j+.42*k))[:,:,None]
    target = np.array([integrate(angles,weights,.35,142.08,g,q,16,24) for q in DRIVES])/GAIN
    r,n = ((142.09999999980002,1.5000308064137562+.01010266968762968j)
           if g else (142.08,1.5+.01j))
    data = visible(angles,weights,r,n)
    def gain(v):
        return 1+.001*complex(*v[:2])
    def slack(v):
        return np.r_[1-v[:2]@v[:2],v[2]-1e4*abs(gain(v)*target-data).ravel()]
    fit = minimize(lambda v:v[2],[0.,0.,10.],method="SLSQP",bounds=[(-1,1)]*2+[(0,None)],
                   constraints=[dict(type="ineq",fun=slack)],options=dict(maxiter=100,ftol=1e-8))
    transfer = gain(fit.x)
    check = visible(angles,weights,r,n,16,24,True)
    e = transfer*target-check
    gap = abs(data-check).max()
    high = abs(e).max()+1e-7
    passed,total = raw(scans,weights,(check+e)/transfer)
    print(g,passed,total,fit.success,transfer,gap,high,
          bool(passed==total and abs(transfer-1)<=.001 and gap<1e-9 and high<=1e-4))


if __name__=="__main__":
    for g,N,batch,case in groups():
        print(N,end=" ")
        replay(case,g)
