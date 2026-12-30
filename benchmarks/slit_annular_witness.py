"""Challenge fixed candidates against the original raw annular readouts."""
from math import log
from slit_visible_joint import np,run,DRIVES,groups,predict,reference
from slit_pole_ports import gradient,annulus
from os_photonics.count_limits import _mean_interval


def model(r,n,q,size,ode):
    u,w = np.polynomial.legendre.leggauss(size)
    a,b = np.cos(np.deg2rad([4.,10.]))
    x = (a+b+(a-b)*u)/2
    angles = np.rad2deg(np.arccos([x,-x]))
    profile = np.array([1+gradient(j)*u+.11j*(3*u*u-1)/2 for j in (0,1)])
    weights = profile*w/2
    if ode:
        fields = reference(532,r,0,counter=q,order=16,mean=n,angles_deg=angles.ravel())
        return (fields["amplitude"][:,0].reshape(2,size)*weights).sum(axis=1)
    return predict(532,r,n,12,angles,[q,q],weights,normalize=False)


def audit(scans,data,alpha=.0125):
    means = []
    def frame(item,y):
        for pair,ref in zip(item["counts"],[1,1j,-1,-1j]):
            for count,s,d in zip(pair,(1,-1),(40,70)):
                means.append((count,item["events_per_unit"]*abs(y+s*ref)**2/2+d))
    for row,values in zip(scans,data):
        for j,key in enumerate(("forward","backward")):
            port = row[key]
            h = (.83+.04*j)*np.exp(1j*(.21-.35*j))
            blank = (.28+.02*j)*np.exp(1j*(.57+.83*j))
            frame(port["blank"],blank)
            frame(port["pilot"],blank+h)
            frame(port["signal"],blank+h*values[j])
            frame(row["ramps"][key],blank+h*gradient(j)/3)
            frame(row["legendre"][0][key],blank+h*.11j/5)
            energy = 1+abs(gradient(j))**2/3+.11**2/5
            meter = row["annular_power"][key]
            rate = port["pilot"]["events_per_unit"]*(1+.8e-6)
            assert meter["scale"][0]<=rate<=meter["scale"][1]
            means.extend([(meter["count"],rate*abs(h)**2*energy+80),(meter["dark"],800)])
    passed = 0
    for c,mu in means:
        a,b = _mean_interval(c,log(2*len(means)/alpha))
        passed += int(a<=mu<=b)
    return passed,len(means)


def check(g,cases):
    valid,r,n,b = run(g,cases,frozen=True,drive_radius=2e-5,visible_alpha=.0125)
    truth = np.array([annulus(142.08,g,[4,10],16,24,True,q) for q in DRIVES])
    closed = np.array([model(r,n,q,16,False) for q in DRIVES])
    ode = np.array([model(r,n,q,24,True) for q in DRIVES])
    gap = abs(closed-ode).max()
    for transfer in (1.,b):
        delta = truth/transfer-ode
        high = abs(delta).max()+1e-7
        coverage = [audit(case["direct"],transfer*(ode+delta)) for case in cases]
        print(g,transfer,gap,high,coverage,
              bool(valid and abs(transfer-1)<=.001 and gap<1e-9 and high<=1e-4
                   and all(x==y for x,y in coverage)))


if __name__=="__main__":
    records = {}
    for g,N,batch,case in groups():
        records.setdefault(g,[]).append(case)
    for g,cases in records.items():
        check(g,cases)
