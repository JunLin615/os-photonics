"""Synthetic base-relative reflective face during a ramp reversal."""
import json
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from os_photonics import solve
from os_physics import mesh

sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from benchmarks.base_critical import support, direct


def run(n):
    model, gauge, knots, drive, lag = support(n)
    grid = mesh.solve([2*n,n,n],[.2,.1,.1],"bench")
    positions = np.array(model["nodes_m"])
    assert np.array_equal(positions,grid["nodes_m"])
    ids, faces = np.unique(np.array(grid["faces"]["z+"]),return_inverse=True)
    faces = faces.reshape(-1,3)
    assert np.allclose(positions[ids,2],.1)
    uv = positions[ids,:2]/[.2,.1]
    for tri in faces:
        a,b,c = uv[tri]
        if np.linalg.det([b-a,c-a])<0:
            tri[1],tri[2] = tri[2],tri[1]
    free = np.setdiff1d(np.arange(positions.size),model["fixed"])
    times = np.unique(np.concatenate([np.linspace(l,r,65) for l,r in zip(knots,knots[1:])]))
    pieces = []
    raw, _ = direct(model,knots,.01*drive,times,216.83874299135,gauge,lag,observe=pieces.append)

    def trace(t):
        state = np.zeros((len(t),positions.size))
        for i,segment in enumerate(pieces):
            mask = (t>=knots[i]) & (t<=knots[i+1])
            if np.any(mask):
                state[np.ix_(mask,free)] = segment(t[mask])[:len(free)].T
        return state

    full = trace(times)
    assert np.max(np.abs(full@gauge-raw)) < 1e-14
    # Source and reference co-move with the clamp. Illumination along -z.
    opd = -2e9*full[:,3*ids+2]
    start, stop = .00325, .01475
    receiver = dict(vertices=uv.tolist(),triangles=faces.tolist())
    requests = []
    for stride in (8,2,1):
        requests.append(dict(task="phaseface",source="synthetic signed moving support",
            receiver_uv=receiver,wavelength_nm=633,orders=[[0,0]],opd_nm=opd[::stride].tolist(),
            exposure=dict(times_s=times[::stride].tolist(),window_s=[start,stop],
                          interpolation="linear",clock="synthetic bench seconds",
                          theta_rad=float(np.pi/2),rate_e_s=1e6)))
    results = [r["result"] for r in solve(requests)]
    assert all(r["status"]=="integrated" for r in results)

    # Independent product quadrature on each triangle, using the dense
    # mechanical trajectory directly instead of the knot interpolant.
    def reference(order):
        nodes, weights = leggauss(order)
        u, w = (nodes+1)/2, weights/2
        bary = np.array([[1-x,x*(1-y),x*y] for x in u for y in u])
        area = np.outer(u*w,w).ravel()/(2*n*n)
        cuts = np.r_[start,times[(times>start)&(times<stop)],stop]
        t = (cuts[:-1,None]+np.diff(cuts)[:,None]*u).ravel()
        wt = np.outer(np.diff(cuts),w).ravel()/(stop-start)
        phase = -4*np.pi*1e9/633*trace(t)[:,3*ids+2]
        mode = sum(np.exp(1j*(phase[:,tri]@bary.T))@area for tri in faces)
        assert abs(len(faces)*area.sum()-1)<1e-12
        return np.array([wt@mode.real,wt@mode.imag,wt@abs(mode)**2])

    exact = reference(12)
    quadrature = float(np.max(abs(exact-reference(8))))
    rows = []
    for r in results:
        m = r["modes"][0]
        gap = np.max(abs(exact-np.array([*m["mean_amplitude"],m["mean_power"]])))
        a,b = m["expected_e"]
        assert abs(a+b+m["rejected_e"]-11500)<1e-7
        assert abs((a-b)/11500+m["mean_amplitude"][1])<1e-11
        rows.append(dict(expected_e=[a,b],rejected_e=m["rejected_e"],
                         quadrature_bound=r["time_error_bound"],motion_gap=float(gap)))
    assert quadrature<1e-7 and rows[-1]["motion_gap"]<rows[0]["motion_gap"]
    return dict(divisions=n,triangles=len(faces),window_s=[start,stop],dense=exact.tolist(),
                quadrature_gap=quadrature,history=rows)


for n in (1,2):
    print(json.dumps(run(n)))
