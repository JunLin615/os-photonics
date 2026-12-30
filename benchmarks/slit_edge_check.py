"""Compare affine edge perturbations to direct DOP853 solid-angle means."""
from itertools import product
from slit_pole_ports import gradient,annulus,np
from os_photonics.slit_visible import _edges,_coefficients


def check():
    report = _coefficients(532,142.08,[1.5,.01],12,0.,0.)
    limits = np.array([4.,10.])
    for z in (1j,-.4-.6j):
        base = annulus(142.08,0,limits,16,24,True,z)
        for delta in (.001,.01):
            cap = np.deg2rad(delta)*np.sin(np.deg2rad(limits+delta))
            ratios = []
            for signs in product((-1,1),repeat=2):
                shifted = limits+delta*np.array(signs)
                steps = (np.cos(np.deg2rad(shifted))-np.cos(np.deg2rad(limits)))/cap
                assert abs(steps).max()<=1
                actual = annulus(142.08,0,shifted,16,24,True,z)-base
                for j in (0,1):
                    v = gradient(j)/3
                    moment = dict(center=[v.real,v.imag],radius=0.)
                    l1 = (abs(gradient(j))**2/3+.11**2/5)**.5
                    terms = list(_edges(report,limits,[delta]*2,(-1)**j,moment,l1,z,0.))
                    linear = sum(x*c for x,(_,c,_) in zip(steps,terms,strict=True))
                    cost = sum(e for _,_,e in terms)
                    ratios.append(abs(actual[j]-linear)/cost)
            print(z,delta,len(ratios),max(ratios))
            assert max(ratios)<=1


if __name__=="__main__":
    check()
