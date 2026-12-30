"""Synthetic base-relative reflective face during a ramp reversal."""
import json
import sys
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh
from os_physics.solid_modes import _system
from os_photonics import solve
from os_photonics.phaseclock import balanced_shift, clock_candidates
from os_physics import mesh

sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from benchmarks.base_critical import support, direct


def modal_check(model, ids, drive, knots, damping, times):
    # Force slope jumps times unit-ramp responses. The second time
    # derivative of a unit-ramp response is the impulse response h.
    free, k, m, mass, _ = _system(**model)
    square, phi = eigh(k,m)
    omega = np.sqrt(square)
    rigid = np.tile(np.eye(3),(len(mass)//3,1))
    force = -drive@(mass[free]@rigid).T@phi
    slopes = np.diff(force,axis=0)/np.diff(knots)[:,None]
    jumps = np.diff(slopes,axis=0,prepend=np.zeros_like(slopes[:1]))
    modes = np.zeros((len(mass),len(square)))
    modes[free] = phi
    vertical = modes[3*ids+2]
    # The homogeneous impulse has initial energy 1/2 and loses energy.
    # Thus |h| <= 1/omega for every nonnegative damping.
    acceleration = (np.cumsum(abs(jumps),axis=0)/omega)@abs(vertical).T
    delta = damping/2
    difference = square-delta**2
    response = np.zeros((len(times),len(ids)))
    for origin,jump in zip(knots,jumps):
        t = np.maximum(times-origin,0.)[:,None]
        frequency = np.sqrt(abs(difference))
        decay = np.exp(-delta*t)
        arg = t*frequency
        h = t*decay*np.sinc(arg/np.pi)
        c = decay*np.cos(arg)
        slow = difference<0
        if slow.any():
            root = frequency[slow]
            a = np.exp(-t*(delta-root))
            b = np.exp(-t*(delta+root))
            h[:,slow] = (a-b)/(2*root)
            c[:,slow] = (a+b)/2
        step = (1-c-delta*h)/square
        ramp = (t-h-damping*step)/square
        response += (ramp*jump)@vertical.T
    return response, acceleration


def run(n,histories):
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
    analytic, acceleration = modal_check(model,ids,.01*drive,knots,216.83874299135,times)
    sampled_gap = float(np.max(abs(opd+2e9*analytic)))
    assert sampled_gap<.001
    requests, allowances = [], []
    for stride in (8,2,1):
        # Integrate the linear interpolation remainder over the actual
        # shutter, averaging the vertex bounds over equal-area triangles.
        bound = 0.
        for l,r in zip(times[::stride],times[stride::stride]):
            a,b = max(l,start),min(r,stop)
            if a>=b:
                continue
            j = np.searchsorted(knots,l,side="right")-1
            assert r<=knots[j+1]
            curvature = acceleration[j][faces].mean()
            def primitive(x):
                u = x-l
                return (r-l)*u*u/4-u**3/6
            bound += curvature*(primitive(b)-primitive(a))
        allowances.append(float(4*np.pi*1e9/633*bound/(stop-start)))
        requests.append(dict(task="phaseface",source="synthetic signed moving support",
            receiver_uv=receiver,wavelength_nm=633,orders=[[0,0]],opd_nm=opd[::stride].tolist(),
            exposure=dict(times_s=times[::stride].tolist(),window_s=[start,stop],
                          interpolation="linear",clock="synthetic bench seconds",
                          theta_rad=float(np.pi/2),rate_e_s=1e6)))
    results = [r["result"] for r in solve(requests)]
    assert all(r["status"]=="integrated" for r in results)

    # Independent product quadrature on each triangle, using the dense
    # mechanical trajectory directly instead of the knot interpolant.
    def reference(order, start=start, stop=stop):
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
    for r, allowance in zip(results,allowances):
        m = r["modes"][0]
        gap = np.max(abs(exact-np.array([*m["mean_amplitude"],m["mean_power"]])))
        a,b = m["expected_e"]
        assert abs(a+b+m["rejected_e"]-11500)<1e-7
        assert abs((a-b)/11500+m["mean_amplitude"][1])<1e-11
        # Conditional on exact mechanical knots, power changes by at
        # most twice the complex amplitude error since |mode| <= 1.
        assert gap <= 2*allowance + 1e-9
        rows.append(dict(amplitude_allowance=allowance,expected_e=[a,b],rejected_e=m["rejected_e"],
                         quadrature_bound=r["time_error_bound"],motion_gap=float(gap)))
    assert quadrature<1e-7 and rows[-1]["motion_gap"]<rows[0]["motion_gap"]
    # Shift both shutters together on the final interpolated history.
    setup = requests[-1]
    histories.append(dict(setup,exposure=setup["exposure"].copy()))
    del setup["exposure"]["window_s"]
    windows = [[.002,.003,1.],[.0035,.0045,-1.]]
    options = dict(source="synthetic shared clock",offset_s=[-.0003,.0003],pieces=16)
    a,b = [balanced_shift(setup,[w],**options)["balanced_e"] for w in windows]
    joint = balanced_shift(setup,windows,**options)
    low,high = joint["balanced_e"]
    # Add a conservative between-sample allowance for every shifted
    # window. Each expanded interval covers all its possible shutters.
    budget = 0.
    for l,r,weight in windows:
        for left,right in zip(times,times[1:]):
            begin = max(left,l+options["offset_s"][0])
            finish = min(right,r+options["offset_s"][1])
            if begin >= finish:
                continue
            j = np.searchsorted(knots,left,side="right")-1
            M = acceleration[j][faces].mean()
            budget += abs(weight)*(finish-begin)*M*(right-left)**2/8
    budget *= 4*np.pi*1e9/633*1e6
    check = []
    for shift in (-.000216,.000051,.000273):
        # New offsets strictly inside bins, dense trajectory and a
        # separate spatial integral. theta=pi/2 selects -Im(mode).
        value = -1e6*sum(w*(r-l)*reference(10,l+shift,r+shift)[1] for l,r,w in windows)
        assert low-budget <= value <= high+budget
        check.append(float(value))
    assert high-low < a[1]-a[0]+b[1]-b[0]
    print(json.dumps(dict(divisions=n,windows=windows,shared_e=[low,high],
                          independent_e=[a[0]+b[0],a[1]+b[1]],
                          held_out_e=check,motion_allowance_e=float(budget))))
    if n == 2:
        # Generate instrument readings independently of phaseface and
        # keep the final shutter entirely outside calibration.
        shift, gain, bias = .000051, 1.04, -6.
        schedule = [[.001,.002],[.003,.004],[.005,.006],[.009,.010],[.013,.014]]
        def allowance(l,r):
            total = 0.
            for left,right in zip(times,times[1:]):
                duration = min(right,r+.0003)-max(left,l-.0003)
                if duration>0:
                    j = np.searchsorted(knots,left,side="right")-1
                    total += duration*acceleration[j][faces].mean()*(right-left)**2/8
            return float(total*4*np.pi*1e9/633*1e6)
        def reading(l,r):
            return float(bias-gain*1e6*(r-l)*reference(10,l+shift,r+shift)[1])
        limits = dict(gain=[.9,1.1],bias_e=[-25.,25.])
        frames = [dict(window_s=[l,r],balanced_e=reading(l,r),saturated=False,
                       error_e=.1+limits["gain"][1]*allowance(l,r))
                  for l,r in schedule[:-1]]
        fit = clock_candidates(setup,frames,predict_window_s=schedule[-1],**limits,**options)
        kept = fit["candidates"]
        assert any(c["offset_s"][0]<=shift<=c["offset_s"][1] and
                   c["gain"][0]<=gain<=c["gain"][1] for c in kept)
        assert len(kept)<options["pieces"]
        l,r = schedule[-1]
        test = balanced_shift(setup,[[l,r,1.]],**options)
        margin = .1+limits["gain"][1]*allowance(l,r)
        # Eliminate the read bias again against each training frame.
        # Take the intersection within one bin, then the union over bins.
        ranges = []
        for c in kept:
            i = c["bin_index"]
            lo,hi = test["bin_bounds_e"][i]
            lower,upper = [],[]
            for frame,prediction in zip(frames,fit["predicted_e"]):
                a,b = prediction[i]
                y,e = frame["balanced_e"],frame["error_e"]
                lower.append(y-e+min(g*(lo-b) for g in c["gain"])-margin)
                upper.append(y+e+max(g*(hi-a) for g in c["gain"])+margin)
            if max(lower)<=min(upper):
                ranges.append([max(lower),min(upper)])
        joint_ranges = [[c["prediction_e"][0]-margin,c["prediction_e"][1]+margin]
                        for c in kept]
        def width(intervals):
            return max(b for a,b in intervals)-min(a for a,b in intervals)
        held = reading(l,r)
        assert any(a<=held<=b for a,b in joint_ranges)
        assert width(joint_ranges)<width(ranges)
        assert any(a<=held<=b for a,b in ranges)
        print(json.dumps(dict(calibration=frames,candidates=kept,
                              withheld_window_s=[l,r],predicted_e=ranges,
                              joint_prediction_e=joint_ranges,withheld_e=held,held_margin_e=margin)))
    return dict(modal_opd_gap_nm=sampled_gap,divisions=n,triangles=len(faces),window_s=[start,stop],dense=exact.tolist(),
                quadrature_gap=quadrature,history=rows)


def compare_meshes(coarse, fine):
    """Keep the shutter and the time interpolation identical in all cases."""
    def read(request):
        result = solve(request)["result"]
        assert result["status"] == "integrated"
        mode = result["modes"][0]
        return np.array([*mode["mean_amplitude"], mode["mean_power"],
                         mode["expected_e"][0]-mode["expected_e"][1]])

    assert coarse["exposure"] == fine["exposure"]
    u, v = [np.array(r["receiver_uv"]["vertices"]) for r in (coarse, fine)]
    c, f = [np.array(r["receiver_uv"]["triangles"]) for r in (coarse, fine)]
    matches = (u[:,None] == v).all(axis=2)
    assert np.all(matches.sum(axis=1) == 1)
    sampled = np.array(fine["opd_nm"])[:,matches.argmax(axis=1)]
    restricted = dict(coarse, opd_nm=sampled.tolist())

    # Every fine triangle must be contained in a coarse one. Verify
    # barycentric prolongation also agrees across shared boundaries.
    lift = np.zeros((len(v),len(u)))
    assigned = np.zeros(len(v),dtype=bool)
    covered = np.zeros(len(f),dtype=bool)
    for tri in c:
        basis = np.c_[u[tri],np.ones(3)]
        bary = np.linalg.solve(basis.T,np.c_[v,np.ones(len(v))].T).T
        inside = np.min(bary,axis=1) >= -1e-13
        covered |= inside[f].all(axis=1)
        weights = bary @ np.eye(len(u))[tri]
        overlap = inside & assigned
        assert np.allclose(lift[overlap], weights[overlap], atol=1e-13, rtol=0)
        lift[inside] = weights[inside]
        assigned |= inside
    assert covered.all() and assigned.all()
    interpolated = sampled @ lift.T
    original, sparse, full = map(read,(coarse,restricted,fine))
    lifted = read(dict(fine,opd_nm=interpolated.tolist()))
    assert np.max(abs(lifted-sparse)) < 1e-6

    # Integrate the linear upper envelope of |delta phase| over time
    # and equal-area P1 elements. The norm of each mode is at most one.
    exposure = fine["exposure"]
    times = np.array(exposure["times_s"])
    start, stop = exposure["window_s"]
    cuts = np.r_[start,times[(times>start)&(times<stop)],stop]
    residual = np.array(fine["opd_nm"])-interpolated
    norm = np.abs(residual[:,f]).mean(axis=(1,2))
    edge = np.interp(cuts,times,norm)
    bound = np.diff(cuts) @ (edge[1:]+edge[:-1])/2/(stop-start)*2*np.pi/fine["wavelength_nm"]
    transfer = full-sparse
    assert np.linalg.norm(transfer[:2]) <= bound+1e-9
    assert abs(transfer[2]) <= 2*bound+1e-9
    assert 1 < abs(transfer[3]) <= exposure["rate_e_s"]*(stop-start)*bound+1e-6
    print(json.dumps(dict(mesh_columns=["real","imag","power","balanced_e"],
                          mechanics_common_vertices=(sparse-original).tolist(),
                          recover_fine_samples=transfer.tolist(), total=(full-original).tolist(),
                          remesh_check=(lifted-sparse).tolist(), amplitude_allowance=float(bound),
                          peak_residual_nm=float(np.max(abs(residual))))))


histories = []
for n in (1,2):
    print(json.dumps(run(n,histories)))
compare_meshes(*histories)
