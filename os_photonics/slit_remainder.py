"""Directional expense beyond first order for one uniform sphere."""
from collections import defaultdict
from math import radians
from .slit_kernel import harmonic
from .slit_family import _basis


def correlated_cost(report, rows, norm, half, motion, fraction, gain,
                    gain_links, offset_links, slit_slope, slit_phase_rad):
    """Upper bound Re sum w*(true-linear) using shared multipole errors."""
    coeff = defaultdict(complex)
    width = {}
    curvature = defaultdict(float)
    mixed = defaultdict(complex)
    receiver = defaultdict(complex)
    residual = 0.
    for name,z,t,j,_,weight in rows:
        w = weight/norm
        p,h = offset_links[name],gain_links[name]
        tail = report["amplitude_tail"]*(1+abs(z))
        rest = tail
        first_error = tail
        for term,basis in zip(report["terms"],_basis(len(report["terms"]))):
            l = term["l"]
            for k,key in enumerate(("a","b")):
                f = term[key]
                c,r,d = (complex(*f[u]) for u in ("center","radius","index"))
                phase = 1+(-1)**(l+1+k)*z
                v = a = b = second = third = 0.
                for m,y in enumerate(basis[k^j]):
                    u = radians(m*half)
                    theta,dt = radians(m*t),radians(m*motion)
                    value,derivative,cap = harmonic(u,theta,slit_slope,phase=slit_phase_rad)
                    v += y*value
                    a += y*derivative*dt
                    b -= y*value*dt**2/2
                    second += abs(y)*cap*dt**2/2
                    third += abs(y)*cap*dt**3/6
                # One complex coefficient defect for each (l, polarization).
                coeff[l,k] += w*phase*v
                width[l,k] = f["error"]
                curvature[p] += (w*phase*b*c).real
                mixed[p,"radius"] += w*phase*a*r
                mixed[p,"index"] += w*phase*a*d
                receiver[h,"radius"] += w*phase*v*r
                receiver[h,"index"] += w*phase*v*d
                receiver[h,"angle",p] += w*phase*a*c
                # Full shift is (1-f)*group + f*individual in normalized units.
                # Bound terms containing the individual part independently.
                rest += abs(phase)*(third*abs(c)+second*(abs(r)+abs(d))
                                    +(abs(a)+second)*f["error"]
                                    +(2-fraction)*fraction*abs(b*c)
                                    +fraction*abs(a)*(abs(r)+abs(d)+gain*abs(c)))
                first_error += abs(phase)*(abs(v)*f["error"]+second*abs(c)
                                          +(abs(a)+second)*(abs(r)+abs(d)+f["error"]))
        residual += abs(w)*(rest+gain*first_error)

    shared = 1-fraction
    expense = sum(abs(v)*width[key] for key,v in coeff.items())
    # Squared group shifts range from zero to one. Only the positive
    # part increases the support in this signed projection.
    expense += shared**2*sum(max(0.,v) for v in curvature.values())
    expense += shared*sum(abs(v.real) if key[1]=="radius" else abs(v)
                          for key,v in mixed.items())
    expense += gain*sum(abs(v)*(shared if len(key)==3 else 1.) for key,v in receiver.items())
    return expense+residual
