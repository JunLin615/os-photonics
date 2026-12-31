"""Reduced stationary thermal and geometric feedback for focus_loss."""
from math import isfinite


def _index(n, slope, rise):
    if callable(n):
        return n(rise)
    value = complex(*n) if isinstance(n,list) else complex(n)
    change = complex(*slope) if isinstance(slope,list) else complex(slope)
    hot = value+change*rise
    return [hot.real,hot.imag]


def deform(case, nodes, rises_K):
    """Map reference-relative node temperatures to a fresh optical problem."""
    layers = case["support_layers"]
    cells = case.get("cells") or []
    if len(nodes)!=len(layers)+len(cells) or len(rises_K)!=len(nodes):
        raise ValueError("supply one node and rise per layer then per cell")
    hot,sites = [],[]
    for j,(node,rise) in enumerate(zip(nodes,rises_K)):
        film = j<len(layers)
        extra = {"dn_z_dK","expansion_K_inv"} if film else {"motion_nm_K"}
        if set(node)-{"bath_W_K","dn_dK","heat_fraction"}-extra or not isfinite(rise):
            raise ValueError("invalid thermal node or temperature rise")
        ref = layers[j] if film else cells[j-len(layers)]
        slope = node.get("dn_dK",0)
        n = _index(ref["n"],slope,rise)
        if film:
            d = ref["thickness_nm"]*(1+rise*node.get("expansion_K_inv",0))
            z = _index(ref.get("n_z",ref["n"]),node.get("dn_z_dK",slope),rise)
            hot.append(dict(ref,n=n,n_z=z,thickness_nm=d))
        else:
            motion = node.get("motion_nm_K",[[0]*len(nodes) for _ in range(3)])
            if len(motion)!=3 or any(len(row)!=len(nodes) for row in motion):
                raise ValueError("expected a 3 by node count motion_nm_K matrix")
            center = [x+sum(a*t for a,t in zip(row,rises_K))
                      for x,row in zip(ref["center_nm"],motion)]
            sites.append(dict(ref,n=n,center_nm=center))
    result = dict(case,support_layers=hot)
    if cells:
        result["cells"] = sites
    return result


def steady(*,case,source,nodes,bath_K,tolerance_K,links=(),relaxation=1,max_steps=30,line_laws=None):
    """Iterate optical absorption, reciprocal conductance and linear deformation."""
    return _iterate(case=case,source=source,nodes=nodes,bath_K=bath_K,tolerance_K=tolerance_K,
                    links=links,relaxation=relaxation,max_steps=max_steps,line_laws=line_laws)


def _iterate(*,case,source,nodes,bath_K,tolerance_K,links,relaxation,max_steps,line_laws,
             storage=None):
    from .focus_loss import solve
    try:
        import numpy as np
    except ImportError:
        return dict(status="missing_dependency",requires=["numpy"])
    if (not isinstance(source,str) or not source.strip()
            or not 0<bath_K<float("inf") or not 0<tolerance_K<float("inf")
            or not 0<relaxation<=1 or type(max_steps)!=int or max_steps<1):
        raise ValueError("expected thermal provenance and positive bath and iteration settings")
    count = len(nodes)
    bath = np.array([n.get("bath_W_K",0) for n in nodes],float)
    multi = isinstance(case,list)
    cases = case if multi else [case]
    if not cases or not np.isfinite(bath).all() or np.any(bath<0):
        raise ValueError("supply optical cases and nonnegative bath conductances")

    def geometry(c):
        return ([layer["thickness_nm"] for layer in c["support_layers"]],
                [cell["center_nm"] for cell in c.get("cells") or []],c.get("pitch_nm"))

    if any(geometry(c)!=geometry(cases[0]) for c in cases):
        raise ValueError("all incoherent sources must share ordered geometry")
    if line_laws is None:
        line_laws = [[{} for _ in nodes] for _ in cases]
    if len(line_laws)!=len(cases) or any(len(row)!=count or any(
            set(law)-{"dn_dK","dn_z_dK","heat_fraction"} for law in row) for row in line_laws):
        raise ValueError("supply only optical slopes and heat fractions per line and node")
    laws = [[dict(node,**law) for node,law in zip(nodes,row)] for row in line_laws]
    fractions = np.array([[n.get("heat_fraction",1) for n in row] for row in laws],float)
    if fractions.shape!=(len(cases),count) or not np.all((fractions>=0)&(fractions<=1)):
        raise ValueError("supply heat fractions in [0,1]")
    matrix = np.diag(bath)
    for i,j,g in links:
        if (any(type(x)!=int or not 0<=x<count for x in (i,j))
                or i==j or not 0<g<float("inf")):
            raise ValueError("expected distinct node indices and a positive conductance")
        matrix[i,i] += g
        matrix[j,j] += g
        matrix[i,j] -= g
        matrix[j,i] -= g
    # Reject floating components explicitly even if roundoff lifts their null mode.
    reached = set(np.flatnonzero(bath))
    pending = list(reached)
    while pending:
        for j in np.flatnonzero(matrix[pending.pop()]<0):
            if j not in reached:
                reached.add(j)
                pending.append(j)
    if storage is None and len(reached)!=count:
        raise ValueError("every node needs a thermal path to the bath")

    history = []
    rise = np.zeros(count)
    forcing = np.zeros(count)
    if storage is not None:
        inertia,previous,scale = storage
        rise = previous.copy()
        matrix += np.diag(inertia)
        forcing = inertia*rise
    for step in range(max_steps):
        hot = [deform(c,law,rise.tolist()) for c,law in zip(cases,laws)]
        responses = [solve(**c) for c in hot]
        absorbed = np.array([r["absorbed_W"]+r.get("cell_absorbed_W",[]) for r in responses])
        per_line = fractions*absorbed
        if storage is not None:
            per_line *= scale[:,None]
        heat = per_line.sum(axis=0)
        ok = all(r["status"]=="computed" for r in responses)
        amplitudes = [[r["total_sqrt_W"] for r in o.get("receivers",[])] for o in responses]
        if storage is not None:
            amplitudes = [[[float(z*s**.5) for z in pair] for pair in line]
                          for line,s in zip(amplitudes,scale)]
        delta = np.linalg.solve(matrix,heat+forcing)-rise
        residual = float(np.max(abs(delta)))
        row = dict(temperature_K=(bath_K+rise).tolist(),heat_W=heat.tolist(),
                   residual_K=residual,imbalance_W=(heat+forcing-matrix@rise).tolist(),
                   optical_status="computed" if ok else "quadrature_unresolved")
        if multi:
            row.update(line_heat_W=per_line.tolist(),line_receiver_sqrt_W=amplitudes,
                       line_status=[r["status"] for r in responses])
        else:
            row.update(receiver_sqrt_W=amplitudes[0])
        history.append(row)
        if not ok:
            status = "quadrature_unresolved"
            break
        if residual<=tolerance_K:
            status = "computed"
            break
        if step+1==max_steps:
            status = "thermal_unresolved"
            break
        rise += relaxation*delta
        if not np.isfinite(rise).all() or min(bath_K+rise)<=0:
            raise ValueError("invalid temperature iterate")
    return dict(status=status,source=source,bath_K=bath_K,tolerance_K=tolerance_K,
                history=history,case=hot if multi else hot[0],
                optical=responses if multi else responses[0],bath_out_W=(bath*rise).tolist())


def transient(*,case,source,nodes,bath_K,tolerance_K,times_s,power_scale,capacity_J_K,
              initial_K=None,links=(),relaxation=1,max_steps=30,line_laws=None):
    """Implicit thermal steps with quasi-static optical return and zero-power gates."""
    try:
        import numpy as np
    except ImportError:
        return dict(status="missing_dependency",requires=["numpy"])

    cases = case if isinstance(case,list) else [case]
    times = np.asarray(times_s,float)
    scales = np.asarray(power_scale,float)
    capacity = np.asarray(capacity_J_K,float)
    initial = np.array([bath_K]*len(nodes) if initial_K is None else initial_K,float)
    if (times.ndim!=1 or len(times)<2 or times[0]!=0 or not np.all(np.diff(times)>0)
            or scales.shape!=(len(times)-1,len(cases)) or np.any(scales<0)
            or capacity.shape!=(len(nodes),) or initial.shape!=capacity.shape
            or np.any(capacity<=0) or np.any(initial<=0)
            or not all(np.isfinite(x).all() for x in (times,scales,capacity,initial))):
        raise ValueError("require increasing clock from zero, interval scales and positive capacities and K")
    rise = initial-bath_K
    intervals = []
    report = dict(source=source,status="computed",initial_K=initial.tolist(),intervals=intervals)
    for i,(dt,scale) in enumerate(zip(np.diff(times),scales)):
        state = _iterate(case=cases,source=source,nodes=nodes,bath_K=bath_K,
                         tolerance_K=tolerance_K,links=links,relaxation=relaxation,
                         max_steps=max_steps,line_laws=line_laws,storage=(capacity/dt,rise,scale))
        if state["status"]!="computed":
            report.update(status=state["status"],failed_interval=i,attempts=state.get("history",[]))
            break
        last = state["history"][-1]
        updated = np.array(last["temperature_K"])-bath_K
        stored = float(capacity@(updated-rise))
        sink = float(dt*sum(state["bath_out_W"]))
        heat = float(dt*sum(last["heat_W"]))
        intervals.append(dict(last,end_s=float(times[i+1]),iterations=len(state["history"]),
                              input_J=heat,stored_change_J=stored,bath_J=sink,
                              balance_J=heat-stored-sink,case=state["case"],power_scale=scale.tolist()))
        rise = updated
    return report


def run(**request):
    """Installed JSON and archive entry for stationary and gated histories."""
    if "grid" in request:
        from . import focus_volume
        volume = focus_volume.transient if "times_s" in request else focus_volume.steady
        return volume(**request)
    if "times_s" in request:
        return transient(**request)
    return steady(**request)


if __name__=="__main__":
    import json
    import sys
    json.dump(run(**json.load(sys.stdin)),sys.stdout,allow_nan=False)
