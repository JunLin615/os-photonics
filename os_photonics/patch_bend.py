"""Equibiaxial laminate with bonded islands and finite optical surface relief."""
import cmath
import math

from . import patch_support, yee_layers
from .rcwa import _real, _index, np


def laminate(laws, temperatures_K, thickness_m, centers_m, fractions, restraint_N_m):
    """Plate force/moment resultants about z=0. z increases into the support."""
    _real(restraint_N_m,False)
    h,z,f,T = (np.asarray(a,float) for a in (thickness_m,centers_m,fractions,temperatures_K))
    if (not laws or restraint_N_m<0 or any(a.shape!=(len(laws),) or not np.isfinite(a).all()
            for a in (h,z,f,T)) or min(h)<=0 or min(f)<=0 or max(f)>1 or min(T)<=0):
        raise ValueError("invalid laminate data")
    for law in laws:
        _real(law["E_Pa"])
        _real(law["alpha_per_K"],False)
        _real(law["reference_K"])
        if not -1<law["nu"]<.5:
            raise ValueError("invalid Poisson ratio")
    E,nu,alpha,ref = (np.array([l[k] for l in laws],float)
                      for k in ("E_Pa","nu","alpha_per_K","reference_K"))
    free = alpha*(T-ref)
    modulus = E/(1-nu)
    A = modulus*f*h
    # Center at the stiffness centroid, including the spring at z=0.
    total = A.sum()+restraint_N_m
    neutral = (A@z)/total
    D = A@((z-neutral)**2+h*h/12)+restraint_N_m*neutral**2
    k = A@((z-neutral)*free)/D
    e = A@free/total-k*neutral
    stress = modulus*(e+k*z-free)
    dz = h*(1+free-2*nu*stress/E)
    force = stress*f*h
    moment = force*z+A*k*h*h/12
    if min(dz)<=0 or min(1+e+k*z-abs(k)*h/2)<=0:
        raise ValueError("nonpositive deformed dimension")
    return dict(strain=float(e),curvature_per_m=float(k),stress_Pa=stress.tolist(),
                area_fraction=f.tolist(),centers_m=z.tolist(),thickness_m=h.tolist(),
                hot_thickness_m=dz.tolist(),force_N_m=force.tolist(),moment_N=moment.tolist(),
                restraint_load_N_m=float(restraint_N_m*e),
                balance_N_m=float(force.sum()+restraint_N_m*e),balance_N=float(moment.sum()))


def _geometry(case,laws,layers,mount,used,thickness,grid,origin_m):
    n = len(laws)
    center = np.array(mount["center_nm"])
    low = (np.array(grid["origin_m"][:2])-origin_m[:2])*1e9
    span = np.multiply(grid["spacing_m"][:2],grid["shape"][:2])*1e9
    tiles = mount["tiles"]
    if len(tiles)!=2 or any(type(i)!=int or not 1<=i<=16 for i in tiles):
        raise ValueError("give two tile counts in 1..16")
    boxes = case["boxes"]
    size = np.array([np.subtract(b["high_nm"],b["low_nm"]) for b in boxes])
    if np.any(size<=0) or any(b["high_nm"][2]!=0 for b in boxes):
        raise ValueError("bond each positive stripe to z=0")
    stripe = size[:,2]*1e-9
    area = size[:,0]*size[:,1]/np.prod(span)
    m = laminate(laws+layers,used,np.r_[stripe,thickness],
                 np.r_[-stripe/2,np.cumsum(thickness)-thickness/2],
                 np.r_[area,np.ones(len(layers))],mount["restraint_N_m"])
    dz = np.array(m["hot_thickness_m"])*1e9
    e,k = m["strain"],m["curvature_per_m"]
    # Project a bonded island at its mean depth onto an axis-aligned box.
    bounds = [(center+(np.array([b["low_nm"][:2],b["high_nm"][:2]])-center)
               *(1+e-k*h/2)) for b,h in zip(boxes,stripe)]
    for i,(a,b) in enumerate(bounds):
        if np.any(a<low) or np.any(b>low+span):
            raise ValueError("bonded stripe exceeds relief footprint")
        if any(np.all((a<d)&(b>c)) for c,d in bounds[:i]):
            raise ValueError("overlapping deformed stripes")

    # Deepest sampled surface defines z=0. Relief is additional top material.
    axes = [np.linspace(x,x+w,i+1) for x,w,i in zip(low,span,tiles)]
    x,y = axes
    faces = [(np.array([x[i],y[j]]),np.array([x[i+1],y[j+1]]))
             for i,j in np.ndindex(*tiles)]
    sag = np.array([-k*1e-9*np.sum(((a+b)/2-center)**2)/2 for a,b in faces])
    sag -= sag.max()
    m.update(relief_z_nm=sag.tolist(),max_slope=float(abs(k)*1e-9*
             np.linalg.norm(np.maximum(abs(low-center),abs(low+span-center)))))
    owners,parts = [],[]
    def add(owner,a,b,top,bottom):
        owners.append(owner)
        parts.append(dict(low_nm=[*a.tolist(),float(top)],high_nm=[*b.tolist(),float(bottom)]))

    for (a,b),z in zip(faces,sag):
        if z<0:
            add(n,a,b,z,0.)
        for i,(c,d) in enumerate(bounds):
            p,q = np.maximum(a,c),np.minimum(b,d)
            if np.all(q>p):
                add(i,p,q,z-dz[i],z)

    # Keep a fixed number of Yee planes, including the old half-space window.
    # A partially occupied plane uses the arithmetic volume mix of epsilon.
    pitch = case["pitch_nm"]
    ref = case["lines"][0]["support"]
    total = sum(l["cells"] for l in ref[:-1])+case["depth"]
    cuts = np.cumsum(dz[n:-1])/pitch
    count = math.ceil(float(cuts[-1])) if len(cuts) else 0
    if count>=total:
        raise ValueError("extend window below deformed interfaces")
    edges = np.r_[0,cuts,count]
    fractions = np.diff(np.clip(edges[None,:]-np.arange(count)[:,None],0,1),axis=1)
    m.update(plane_fractions=fractions.tolist(),interface_nm=(cuts*pitch).tolist())
    lines = []
    for line in case["lines"]:
        if [r["cells"] for r in line["support"][:-1]]!=[r["cells"] for r in ref[:-1]]:
            raise ValueError("use identical layer geometry on every line")
        cold = [*map(_index,line["indices"]),
                *(cmath.sqrt(yee_layers.permittivity(r)) for r in line["support"])]
        indices = []
        for a,l,t,s in zip(cold,laws+layers,used,m["stress_Pa"]):
            v = a+complex(l["dn_per_K"],l["dk_per_K"])*(t-l["reference_K"])+l["dn_per_Pa"]*s
            indices.append(_index([float(v.real),float(v.imag)]))
        eps = np.array(indices[n:])**2
        for v in eps:
            yee_layers.permittivity(dict(epsilon_r=[float(v.real),float(v.imag)]))
        stack = [dict(cells=1,epsilon_r=[float(v.real),float(v.imag)]) for v in fractions@eps]
        stack.append(dict(epsilon_r=[float(eps[-1].real),float(eps[-1].imag)]))
        lines.append(dict(line,support=stack,indices=[[indices[i].real,indices[i].imag]
                                                     for i in owners]))
    return dict(case,boxes=parts,lines=lines,depth=total-count),m,owners,np.arange(count+1)


def solve(*,case,grid,origin_m,laws,support_laws,mount,max_steps,tolerance_K,
          relaxation=1.,max_omitted_W=None):
    """Iterate optical work and registered finite thermal means with plate bending."""
    return patch_support._iterate(case,grid,origin_m,laws,support_laws,mount,max_steps,
                                  tolerance_K,relaxation,max_omitted_W,_geometry)


def example():
    args = patch_support.example()
    args["grid"].update(origin_m=[-80e-9,-80e-9,-45e-9],spacing_m=[40e-9,40e-9,45e-9],
                        shape=[5,4,9])
    args["mount"]["tiles"] = [3,3]
    args["laws"] = [dict(reference_K=300.,valid_K=[295.,320.],E_Pa=110e9,nu=.28,
                         alpha_per_K=1e-4,dn_per_K=.001,dk_per_K=.0001,dn_per_Pa=2e-11)
                    for _ in args["laws"]]
    return args
