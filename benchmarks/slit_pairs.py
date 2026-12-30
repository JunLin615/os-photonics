"""Choose up to four slit pairs on a design model. Check independent synthetic targets."""
from scipy.optimize import linprog
from radial_reference import request, reference, np
from os_photonics import solve
from os_photonics.slit_family import bound
from os_photonics.slit_pairs import directions
from os_photonics.utilities import guide


def select(q):
    angles = list(range(15,166,15))
    jobs = [dict(request(q["wavelength_nm"],142.08,.001),counter=dict(amplitude=[0,s]),
                 angles_deg=angles,slit_half_deg=.5) for s in (1,-1)]
    design = [f for r in solve(jobs) for f in r["result"]["standing"]["slit"]["angular"]]
    pairs = [dict(counter=j["counter"]["amplitude"],angle_deg=t) for j in jobs for t in angles]
    opts = {k:q[k] for k in ("wavelength_nm","radius_nm","n","max_order","radius_error_nm",
                             "index_radius","slit_half_deg","offset_limit_deg","gain_error")}
    rows = directions(**opts,pairs=pairs)["pairs"]
    gain = []
    gradient = []
    for row,p in zip(rows,design):
        w = [complex(*v) for v in row["weights"]]
        gain.append(sum(a*complex(*p[k]) for a,k in zip(w,("S1","S2"))).real)
        gradient.append([row["radius"],*row["index"]])
    # Signed mixture, with a box relaxation for the complex index disk.
    g = np.array(gradient+[[ -v for v in r] for r in gradient])
    e = np.array([r["remainder"] for r in rows])
    score = np.r_[np.array(gain)-e,-np.array(gain)-e]
    constraints = np.block([[g.T,-np.eye(3)],[-g.T,-np.eye(3)]])
    sol = linprog(np.r_[-score,np.ones(3)]*1e5,A_ub=constraints,b_ub=np.zeros(6),
                  A_eq=np.r_[np.ones(len(g)),np.zeros(3)][None,:],b_eq=[1.])
    if not sol.success:
        raise ArithmeticError(sol.message)
    signed = sol.x[:len(rows)]-sol.x[len(rows):-3]
    choice = []
    for i in np.argsort(-abs(signed))[:4]:
        if abs(signed[i])>1e-10:
            w = [[float(signed[i]*v) for v in weight] for weight in rows[i]["weights"]]
            choice.append((pairs[i],w,design[i]))
    if not choice:
        raise ArithmeticError("vanishing mixture")
    return choice


def independent(wave,d,pair,order,count):
    nodes,weights = np.polynomial.legendre.leggauss(count)
    ref = reference(wave,142.08,d,counter=complex(*pair["counter"]),order=order,
                    angles_deg=pair["angle_deg"]+.5*nodes)
    return weights@ref["amplitude"]/2


def challenge(wave):
    q = guide("slit_family")["example"]
    q.update(wavelength_nm=wave,observation_error=2e-6,differential_gain=1e-6,
             differential_offset_deg=.00002)
    choice = select(q)
    print(wave,[(p["counter"][1],p["angle_deg"]) for p,_,_ in choice],flush=True)
    for d in (.001,.0008):
        rows = []
        discrepancies = []
        for i,(pair,weights,model) in enumerate(choice):
            y = independent(wave,d,pair,12,16)
            discrepancies.extend(abs(y-independent(wave,d,pair,15,24)))
            if d!=.001:
                job = dict(request(wave,142.08,d),counter=dict(amplitude=pair["counter"]),
                           angles_deg=[pair["angle_deg"]],slit_half_deg=.5)
                model = solve(job)["result"]["standing"]["slit"]["angular"][0]
            for value,k,w in zip(y,("S1","S2"),weights):
                discrepancies.append(abs(value-complex(*model[k])))
                rows.append(dict(pair,group=str(i),channel=k,weight=w,
                                 observed=[float(value.real),float(value.imag)]))
        if not max(discrepancies)<=1e-7:
            print(d,"unresolved",max(discrepancies))
            continue
        report = bound(**dict(q,readings=rows))
        print(d,report["status"],report["lower"],max(discrepancies),flush=True)


if __name__=="__main__":
    for line in (420,425,430,435,440,445):
        challenge(line)
