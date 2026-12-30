"""Find projection weights with an independent polynomial basis and optional SciPy."""
import json
import sys
from math import sqrt
import numpy as np
from scipy.optimize import linprog
from radial_family import GEOMETRY, enclosure, independent, solve
from os_photonics.slit_family import bound


def design(wave, per_angle):
    q = dict(wavelength_nm=wave,radius_nm=142.08,n=[1.5,.01],max_order=12)
    box = dict(radius_error_nm=.02,index_radius=sqrt(2)*.0001)
    report = solve(dict(q,task="mie",coefficient_range=box,counter=dict(amplitude=[0,1]),
                        force_irradiance_W_m2=1))["result"]["standing"]["coefficient_range"]
    observations = independent(wave,np.zeros(6),.001)[:-1]
    groups = 5 if per_angle else 2
    dim = 3+3*groups
    rows = []
    values = []
    for iz,(z,angles) in enumerate(GEOMETRY):
        for angle in angles:
            group = len(rows)//2 if per_angle else iz
            for j in (0,1):
                y = observations[len(rows)]
                c,g,e = enclosure(report["terms"],report["amplitude_tail"],z,angle,j)
                grad = np.zeros(dim,complex)
                grad[:3] = g[:3]*[1,sqrt(2),sqrt(2)]
                grad[3+3*group:6+3*group] = g[3:]
                values.append((y-c,grad,e))
                rows.append(dict(group=str(group),angle_deg=angle,channel=("S1","S2")[j],
                                 counter=[0,z.imag],observed=[float(y.real),float(y.imag)]))
    # Use a box relaxation to propose weights only. The verifier recomputes
    # disk supports and a remainder using its own angular recurrence.
    delta,grad,rem = map(np.asarray,zip(*values))
    phases = np.exp(2j*np.pi*np.arange(32)/32)
    obj = ((delta[:,None]*phases).real-rem[:,None]).ravel()
    G = (grad[:,None,:]*phases[None,:,None]).real.reshape(-1,dim)
    A = np.block([[G.T,-np.eye(dim)],[-G.T,-np.eye(dim)]])
    sol = linprog(np.r_[-obj,np.ones(dim)],A_ub=A,b_ub=np.zeros(2*dim),
                  A_eq=np.r_[np.ones(len(obj)),np.zeros(dim)][None,:],b_eq=[1.])
    if not sol.success:
        raise ArithmeticError(sol.message)
    weights = sol.x[:-dim].reshape(-1,len(phases))@phases
    for row,w in zip(rows,weights):
        row["weight"] = [float(w.real),float(w.imag)]
    return dict(q,**box,source="synthetic graded target, independent radial propagation",
                slit_half_deg=.5,offset_limit_deg=.1,gain_error=.001,
                readings=rows,margin=1e-7,error=1e-4)


def check_remainder():
    """Reconstruct two independent fields across the radius and complex-index disk."""
    from radial_reference import reference
    from os_photonics.slit_family import _field
    from os_photonics.utilities import guide
    q = guide("slit_family")["example"]
    box = {k:q[k] for k in ("radius_error_nm","index_radius")}
    report = solve(dict(task="mie",wavelength_nm=405,radius_nm=142.08,n=[1.5,.01],
                        max_order=12,coefficient_range=box,counter=dict(amplitude=[0,1]),
                        force_irradiance_W_m2=1))["result"]["standing"]["coefficient_range"]
    nodes,weights = np.polynomial.legendre.leggauss(24)
    worst = 0.
    for side in (-1,1):
        for u in np.exp(2j*np.pi*np.arange(4)/4):
            for z,t in ((1j,90),(-1j,45)):
                points = t + np.array([-.1,.1])[:,None] + .5*nodes
                ref = reference(405,142.08+.02*side,0,counter=z,order=15,
                                angles_deg=points.ravel(),mean=1.5+.01j+u*box["index_radius"])
                avg = np.einsum("ijk,j->ik",ref["amplitude"].reshape(2,-1,2),weights/2)
                for j in (0,1):
                    c,r,n,a,g,e = _field(report,z,t,j,.5,.1,.001)
                    for sign,y in zip((-1,1),avg[:,j]):
                        for v in (1,-1,1j,-1j):
                            ratio = abs((1+.001*v)*y-(c+side*r+n*u+sign*a+v*g))/e
                            if not ratio <= 1:
                                raise ArithmeticError("escaped affine enclosure")
                            worst = max(worst,ratio)
    print("405 nm worst remainder fraction",worst)


if __name__ == "__main__":
    if sys.argv[1:]==["--check"]:
        check_remainder()
    elif sys.argv[1:]==["--example"]:
        print(json.dumps(design(405,True),indent=2))
    else:
        for wave in (532,488,405,594,780):
            for per_angle in (False,True):
                q = design(wave,per_angle)
                r = bound(**q)
                print(wave,per_angle,r["status"],r["lower"],r["cost"]["remainder"],flush=True)
