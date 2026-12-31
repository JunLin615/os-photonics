"""Passive scalar layers in a Yee background, exp(-i omega t)."""
import math


def permittivity(layer):
    e = layer["epsilon_r"]
    if isinstance(e, list) and len(e)==2:
        e = complex(*e)
    elif type(e) not in (int,float):
        raise ValueError("expected epsilon_r or [real, imaginary]")
    if not (1<=e.real<math.inf and 0<=e.imag<math.inf):
        raise ValueError("expected a passive dielectric with Re epsilon_r >= 1")
    return e


def check(layers, *, absorbing=False):
    if not layers:
        raise ValueError("missing final medium")
    for row in layers[:-1]:
        if set(row)!={"cells","epsilon_r"} or type(row["cells"])!=int or row["cells"]<=0:
            raise ValueError("give each passive layer a positive integer cells")
    if absorbing:
        if set(layers[-1])!={"epsilon_r"} or not permittivity(layers[-1]).imag:
            raise ValueError("end with an absorbing half-space")
    elif set(layers[-1])!={"epsilon_r"} or type(layers[-1]["epsilon_r"]) not in (int,float):
        raise ValueError("end with a transparent half-space")
    return max(abs(permittivity(row)) for row in layers)


def waves(t,rho2,layers,*,fields=None):
    """TE, TM tangential E, referenced to the first and final interfaces."""
    import numpy as np
    def medium(e):
        p = np.sqrt(e*t*t-rho2+0j)
        q = 2*np.arcsin(p/2)
        return p,q,np.stack((np.sin(q),np.sin(q)*e*t*t/p**2))
    pb,qb,yb = medium(permittivity(layers[-1]))
    load = yb
    step = 1.
    below = 0.
    transfers = []
    # below is reflection at the distal face of layer i+1, looking forward.
    for row in reversed([dict(epsilon_r=1,cells=0),*layers[:-1]]):
        p,q,y = medium(permittivity(row))
        local = (y-load)/(y+load)
        back = below*step**2
        denom = 1+local*back
        transfers.append(((1+local)/denom,back,step,below,load))
        below = (local+back)/denom
        load,step = y,np.exp(1j*q*row["cells"])
    f = 1.
    heat = []
    for row,(ratio,back,step,far,admittance) in zip(layers,reversed(transfers)):
        f = f*ratio
        if fields is not None:
            # Incoming amplitudes at near and far faces, respectively.
            fields.append((f,f*step*far))
        if "cells" in row:
            def flux(r):
                return ((1+r).conj()*admittance*(1-r)).real
            if permittivity(row).imag:
                heat.append(abs(f)**2*(flux(back)-abs(step)**2*flux(far))/abs(y))
            else:
                heat.append(np.zeros_like(y.real))
        f = f*step
    return p,q,below,pb,qb,f,abs(f)**2*yb.real/abs(y),heat


def response(*,t,rho,layers):
    """Real transverse momentum scan. Power fractions apply for rho < t."""
    import numpy as np
    if not .15<=t<=1 or t*math.sqrt(check(layers))>=1.9:
        raise ValueError("outside lattice band")
    r = np.asarray(rho,float)
    if r.ndim!=1 or not len(r) or not np.all((r>=0)&(r<math.sqrt(8))):
        raise ValueError("supply transverse lattice momentum magnitudes")
    if any(np.any(abs(r**2-e*t*t)<1e-14) for e in [1,*map(permittivity,layers)]):
        raise ValueError("avoid exact critical circles")
    _,_,refl,_,_,trans,power,heat = waves(t,r*r,layers)
    def pairs(v):
        return np.stack((v.real,v.imag),axis=-1).tolist()
    return dict(basis=["TE","TM"],rho=r.tolist(),propagating=(r<t).tolist(),
                reflection=pairs(refl),transmission=pairs(trans),substrate=power.tolist(),
                layer_heat=[h.tolist() for h in heat])


def poles(*,t,layers):
    """Find real bound channels by inertia of the two exterior-eliminated problems."""
    import numpy as np
    peak = check(layers)
    if not .15<=t<=1 or t*math.sqrt(peak)>=1.9:
        raise ValueError("outside lattice band")
    eps = [permittivity(m) for m in layers]
    if any(e.imag for e in eps) or peak<=eps[-1].real:
        return []
    if sum(m["cells"] for m in layers[:-1])>512:
        raise ValueError("guided spectrum supports at most 512 finite intervals")
    env = np.array([1,eps[-1]],float)
    media = np.array([1,*[e.real for m,e in zip(layers,eps) if "cells" in m
                           for _ in range(m["cells"])],eps[-1]],float)
    roots = []
    for j,name in enumerate(("TE","TM")):
        # TE uses nodal E, TM uses H on intervals, including one extra
        # exterior interval on each side. Both pencils increase with rho².
        if not j:
            mass = np.ones(len(media)-1)
            off = np.ones(len(mass)-1)
            diag = -.5*t*t*(media[:-1]+media[1:])
        else:
            mass = 1/media
            off = 2/(media[:-1]+media[1:])
            diag = np.full(len(media),-t*t)
        diag[1:] += off
        diag[:-1] += off
        def pencil(x):
            k = 2*np.arcsinh(np.sqrt(np.maximum(x[:,None]-env*t*t,0))/2)
            d = diag[:,None]+mass[:,None]*x
            d[[0,-1]] += (-np.expm1(-k)/env**j).T
            return d,k
        def inertia(x):
            d,_ = pencil(x)
            for i,a in enumerate(off):
                d[i+1] -= a*a/np.where(d[i]==0,-1e-200,d[i])
            return (d<0).sum(axis=0)
        edge = t*t*env[1]
        count = int(inertia(np.array([edge]))[0])
        if not count:
            continue
        low = np.full(count,edge)
        high = np.full(count,t*t*peak)
        for _ in range(55):
            mid = (low+high)/2
            left = inertia(mid)>np.arange(count)
            low, high = np.where(left,mid,low),np.where(left,high,mid)
        for x in high:
            d,k = pencil(np.array([x]))
            if min(k[0])<1e-7:
                raise ArithmeticError("guided mode unresolved at cutoff")
            mat = np.diag(d[:,0])-np.diag(off,1)-np.diag(off,-1)
            ev,v = np.linalg.eigh(mat)
            index = np.argmin(abs(ev))
            if abs(ev[index])>1e-10 or np.sum(abs(ev)<1e-12)>1:
                raise ArithmeticError("unresolved guided eigenvalue")
            v = v[:,index]
            derivative = mass.copy()
            derivative[[0,-1]] += np.exp(-k[0])/(2*np.sinh(k[0])*env**j)
            # Residue in h = sqrt(rho²-t²). For TM the magnetic
            # reflection is -r exp(-k) at the first exterior H interval.
            h = math.sqrt(x-t*t)
            residue = (1 if not j else -np.exp(k[0,0]))*np.sinh(k[0,0])*v[0]**2/(h*(derivative@v**2))
            roots.append(dict(polarization=name,rho=math.sqrt(x),h=h,residue=float(residue)))
    return roots
