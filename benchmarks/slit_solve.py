"""Post hoc primal and dual checks for paired slit observations."""
from radial_reference import reference, np
from slit_pairs import select
from os_photonics.utilities import guide
from os_photonics.slit_solve import compare


def fields(pairs,wave,radius,d,n,groups=None):
    # Evaluate both beams from one forward solution using meridional parity.
    nodes,weights = np.polynomial.legendre.leggauss(16)
    points = np.array([p["angle_deg"]+(groups[str(i)]["offset_deg"] if groups else 0)
                       for i,p in enumerate(pairs)])[:,None]+.5*nodes
    angles = np.stack((points,180-points))
    ref = reference(wave,radius,d,counter=0,mean=n,angles_deg=angles.ravel())
    front,back = np.einsum("ijkl,k->ijl",ref["amplitude"].reshape(2,-1,16,2),weights/2)
    for i,p in enumerate(pairs):
        gain = complex(*groups[str(i)]["gain"]) if groups else 1
        yield from gain*(front[i]+complex(*p["counter"])*back[i]*[1,-1])


def study(wave,d,pairs):
    q = guide("slit_family")["example"]
    q.update(wavelength_nm=wave,observation_error=2e-6,differential_gain=1e-6,
             differential_offset_deg=.00002,readings=[])
    target = fields(pairs,wave,142.08,d,1.5+.01j)
    for i,p in enumerate(pairs):
        for k in ("S1","S2"):
            y = next(target)
            q["readings"].append(dict(p,group=str(i),channel=k,observed=[float(y.real),float(y.imag)]))
    return q


def audit(q):
    result = compare(study=q)
    candidate = result["candidate"]
    pairs = q["readings"][::2]
    actual = list(fields(pairs,q["wavelength_nm"],candidate["radius_nm"],0,
                         complex(*candidate["n"]),candidate["groups"]))
    delta = max(abs(a-complex(*b)) for a,b in zip(actual,result["check"]["predicted"]))
    residual = max(abs(a-complex(*b["observed"])) for a,b in zip(actual,q["readings"]))
    if not delta<=1e-7 or (result["status"]=="not_excluded" and residual+1e-7>1e-4):
        raise ArithmeticError("independent replay unresolved")
    print(q["wavelength_nm"],len(pairs),result["status"],result["projection"]["lower"],
          result["check"]["upper"],delta,flush=True)


if __name__=="__main__":
    for wave in (430,435,440,445):
        q = dict(guide("slit_family")["example"],wavelength_nm=wave)
        selected = [p for p,_,_ in select(q)]
        full = [dict(counter=[0,s],angle_deg=t) for s in (1,-1) for t in range(15,166,15)]
        for d in (.001,.0008):
            print("gradient",d,flush=True)
            for pairs in (selected,full):
                audit(study(wave,d,pairs))
