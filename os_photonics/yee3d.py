"""Real-time Maxwell fields and Ohmic energy in a finite rectangular PEC cavity."""
import json
import math
import sys

C = 299792458.
MU = 4e-7*math.pi
EPS = 1/(MU*C*C)


def solve(*, source, shape, pitch_nm, courant, steps, cells, drives, probes, save_fields=False):
    """Integrate edge E and face H with prescribed half-step free currents."""
    try:
        import numpy as np
    except ModuleNotFoundError as exc:
        if exc.name != "numpy":
            raise
        return dict(status="missing_dependency",package="numpy")

    def real(x):
        return type(x) in (int,float) and math.isfinite(x)

    if (not isinstance(source,str) or not source.strip() or len(shape)!=3
            or any(type(n)!=int or n<2 for n in shape)
            or not real(pitch_nm) or pitch_nm<=0 or not real(courant)
            or not 0<courant<1/math.sqrt(3) or type(steps)!=int or steps<1
            or type(save_fields)!=bool or not drives):
        raise ValueError("require xyz box, positive pitch and steps, stable Courant number and drives")
    dx = pitch_nm*1e-9
    dt = courant*dx/C

    def location(ijk,axis=None):
        if (len(ijk)!=3 or any(type(i)!=int or not (0 if axis is None or j==axis else 1)<=i<n
                                for j,(i,n) in enumerate(zip(ijk,shape)))):
            raise ValueError("require a voxel or an electric edge away from tangential PEC walls")
        return tuple(ijk)

    er,sigma = np.ones(shape),np.zeros(shape)
    occupied = set()
    for cell in cells:
        if set(cell)!={"ijk","epsilon_r","sigma_S_m"}:
            raise ValueError("specify cell ijk, epsilon_r and sigma_S_m")
        key = location(cell["ijk"])
        r,s = cell["epsilon_r"],cell["sigma_S_m"]
        if key in occupied or not real(r) or r<1 or not real(s) or s<0:
            raise ValueError("use distinct cells, epsilon_r >= 1 and passive conductivity")
        occupied.add(key)
        er[key],sigma[key] = r,s

    def edges(entries,drive):
        for row in entries:
            if (set(row)!=({"axis","ijk","J_A_m2"} if drive else {"axis","ijk"})
                    or row["axis"] not in ("x","y","z")):
                raise ValueError("supply axis and lower edge node, plus half-step drive samples")
            axis = "xyz".index(row["axis"])
            key = location(row["ijk"],axis)
            if drive and (len(row["J_A_m2"])!=steps or not all(map(real,row["J_A_m2"]))):
                raise ValueError("require one finite free current density per time step")
            yield axis,key

    active = list(edges(drives,True))
    monitors = list(edges(probes,False))
    axes = range(3)
    e = [np.zeros([n+(i!=j) for j,n in enumerate(shape)]) for i in axes]
    h = [np.zeros([n+(i==j) for j,n in enumerate(shape)]) for i in axes]
    inside = [tuple(slice(None) if i==j else slice(1,-1) for j in axes) for i in axes]

    def average(array,i):
        for j in axes:
            if j==i:
                continue
            lo,hi = [tuple(s if k==j else slice(None) for k in axes)
                     for s in (slice(None,-1),slice(1,None))]
            array = .5*(array[lo]+array[hi])
        return array

    eps = [EPS*average(er,i) for i in axes]
    conductance = [average(sigma,i) for i in axes]

    def curl(field,i):
        j,k = (i+1)%3,(i+2)%3
        return (np.diff(field[k],axis=j)-np.diff(field[j],axis=k))/dx

    inner_h = [h[i][tuple(slice(1,-1) if i==j else slice(None) for j in axes)] for i in axes]
    work = 0.
    loss = np.zeros(shape)
    history = [[] for _ in probes]
    for step in range(steps):
        for i in axes:
            h[i] -= dt/MU*curl(e,i)
        rhs = [curl(inner_h,i) for i in axes]
        for (i,key),row in zip(active,drives):
            local = tuple(x-(j!=i) for j,x in enumerate(key))
            rhs[i][local] -= row["J_A_m2"][step]
        mid = []
        for i in axes:
            old = e[i][inside[i]]
            delta = dt*(rhs[i]-conductance[i]*old)/(eps[i]+dt*.5*conductance[i])
            field = np.zeros_like(e[i])
            field[inside[i]] = old+.5*delta
            mid.append(field)
            loss += average(field**2,i)
            old += delta
        work -= sum(row["J_A_m2"][step]*mid[i][key] for (i,key),row in zip(active,drives))*dt*dx**3
        for trace,(i,key) in zip(history,monitors):
            trace.append(float(e[i][key]))

    loss *= sigma*dt*dx**3
    # The two magnetic half steps straddle the final E sample.
    electric = sum(np.sum(eps[i]*e[i][inside[i]]**2) for i in axes)*dx**3/2
    magnetic = sum(np.sum(h[i]*(h[i]-dt/MU*curl(e,i))) for i in axes)*MU*dx**3/2
    total = float(loss.sum())
    result = dict(source=source,status="computed",boundary="PEC",shape=shape,pitch_nm=pitch_nm,
                  steps=steps,dt_s=dt,probes=[dict(p,E_V_m=trace) for p,trace in zip(probes,history)],
                  cells=[dict(cell,dissipated_J=float(loss[tuple(cell["ijk"])])) for cell in cells],
                  work_J=float(work),dissipated_J=total,stored_J=float(electric+magnetic),
                  balance_J=float(work-total-electric-magnetic))
    if save_fields:
        result.update(E_V_m=[x.tolist() for x in e],H_A_m=[x.tolist() for x in h])
    json.dumps(result,allow_nan=False)
    return result


if __name__=="__main__":
    json.dump(solve(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
