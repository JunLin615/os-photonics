"""Convert cooling ages and integrated cell watts to a Physics transient request."""
import numpy as np
from .thermal_receiver import _intervals


def request(*, length_m, conductivity_W_mK, capacity_J_m3K, cells, points_m,
            power_W, receivers_m, offsets_s, history, ends_s, bath_K, scale):
    """Return a sparse exponential mixed cube and frame indices for instantaneous gates."""
    if (type(cells) is not int or cells<1 or not all(0<x<np.inf for x in
            (length_m,conductivity_W_mK,capacity_J_m3K,bath_K,scale))):
        raise ValueError("need a positive grid and physical scales")
    _intervals(receivers_m,length_m)
    power, xyz, pulses, delays, ends = [np.asarray(x,float) for x in
                                        (power_W,points_m,history,offsets_s,ends_s)]
    if (power.ndim!=1 or not len(power) or xyz.shape!=(len(power),3)
            or delays.shape!=(len(receivers_m),) or pulses.ndim!=2 or not len(pulses)
            or pulses.shape[1]!=3 or np.any(pulses[:,0]>=pulses[:,1])
            or ends.ndim!=1 or not len(ends) or np.any(ends<=0)
            or not all(np.all((x>=0)&np.isfinite(x)) for x in (power,xyz,pulses,delays,ends))):
        raise ValueError("invalid powers, cells, pulse ages or receivers")
    h = length_m/cells
    local = xyz/h
    ix = np.floor(local)
    if np.any(ix>=cells) or not np.all(abs(local-ix-.5)<=1e-10):
        raise ValueError("deposit onto cell centers first")
    loads = np.zeros((cells,)*3)
    np.add.at(loads,tuple(ix.astype(int).T),power)
    flat = loads.ravel(order="F")*scale
    origin = max(pulses[:,1])
    start, stop = origin-pulses[:,1], origin-pulses[:,0]
    samples = origin+(ends[:,None]+delays)
    times = np.unique(np.r_[start,stop,origin,samples.ravel()])
    if (not np.isfinite(times).all() or np.any(start>=stop) or np.any(samples<=origin)
            or np.unique(samples).size!=np.unique(ends[:,None]+delays).size):
        raise ArithmeticError("unresolved time coordinates")
    extra = []
    for t in times[:-1]:
        level = pulses[(start<=t)&(t<stop),2].sum()
        row = flat*level
        if not np.isfinite(row).all():
            raise ArithmeticError("unresolved power")
        extra.append(row.tolist())
    probes = {}
    for i,box in enumerate(np.asarray(receivers_m,float)):
        probes[str(i)] = dict(frame="bench",low_m=box[:,0].tolist(),
                              high_m=box[:,1].tolist(),grid_modal=True)
    grid = dict(shape=[cells]*3,spacing_m=[h]*3,frame="bench",k_W_mK=conductivity_W_mK,
                capacity_J_m3K=capacity_J_m3K,faces={"z-":dict(temperature_K=bath_K)})
    case = dict(kind="thermal",grid=grid,initial_K=[bath_K]*cells**3,times_s=times.tolist(),
                extra_power_W=extra,integrator="sparse_exponential",grid_probes=probes)
    return dict(request=case, off_s=float(origin),scale=scale,bath_K=bath_K,
                indices=np.searchsorted(times,samples).tolist())
