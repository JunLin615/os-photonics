"""Through-layer temperature variation for local lateral feedback."""
from .guided_lateral import _project
from .guided_smooth import smooth_bound


def _faces(coeff, source, thermal, frequency_Hz, length_m):
    """Recover face minus layer mean directly from both fluxes."""
    import numpy as np
    cap = thermal["cap"]
    k, c = cap["conductivity_W_mK"], cap["capacity_J_m3K"]
    d = cap["thickness_m"]/thermal["count"]
    w = np.arange(len(coeff))[:, None, None]*2*np.pi*frequency_Hz
    m = np.arange(coeff.shape[2])
    u2 = ((m*np.pi/length_m)**2+1j*w*c/k)*d*d
    u = np.sqrt(u2)
    # d times the jump in inward temperature derivative.
    jump = u2*coeff-d*source/(k*thermal["area_m2"])
    right = np.cumsum(jump, axis=1)
    left = np.pad(right[:, :-1], ((0, 0), (1, 0), (0, 0)))
    small = abs(u) < .01
    v = np.where(small, 1., u)
    inv_sinh = 2*np.exp(-v)/(-np.expm1(-2*v))
    a = np.where(small, 1/3-u2/45+2*u2*u2/945, (1/np.tanh(v)-1/v)/v)
    b = np.where(small, -1/6+7*u2/360-31*u2*u2/15120, (inv_sinh-1/v)/v)
    return right*b-left*a, right*a-left*b, jump, u2


def layer_gap(**settings):
    """Enclose maximum departure from the corresponding local layer mean.

    Same inputs as smooth_bound. The optical law continues to see layer
    means, and volumetric heating is uniform within each layer.
    """
    import numpy as np
    s = settings
    test = smooth_bound(**s, source_profile=True)
    if test["status"] != "local":
        return dict(status="unresolved_feedback", feedback=test)
    q, edges = np.asarray(s["power_W"]), np.asarray(s["edges"])
    thermal, modes, length = s["thermal"], s["modes"], s["length_m"]
    h = np.arange(len(q))
    m = np.arange(modes+1)
    factor = np.where(h == 0, 1., 2.)
    basis, project = _project(thermal, length, q.shape[1], modes,
                              (h*s["frequency_Hz"]).tolist(), edges)
    coeff = project(q)
    source = (q.transpose(0, 2, 1) @ basis.T)*(1.+(m != 0))
    front, back, jump, u2 = _faces(coeff, source, thermal, s["frequency_Hz"], length)
    # The interpolation remainder A for the deviation D is bounded by
    # (|u|^2 max|D|+|jump|)/8 and max|D| <= max|D_faces|+A.
    if np.max(abs(u2)) >= 8:
        return dict(status="unresolved_depth")
    face = np.maximum(abs(front), abs(back))
    depth = (abs(u2)*face+abs(jump))/(8-abs(u2))
    intervals = max(modes+1, s["intervals"])

    def range_x(a):
        # Even extension evaluates all harmonics at both edges.
        values = np.fft.ifft(a, n=2*intervals, axis=2, norm="forward")
        x = (values[:, :, :intervals+1]+np.roll(values[:, :, ::-1], 1, axis=2)[:, :, :intervals+1])/2
        high = np.einsum("f,fjx->jx", factor, abs(x))
        idx = high.argmax(axis=1)
        subset = x[:, np.arange(q.shape[2]), idx]
        sampled = abs(np.fft.irfft(subset, n=s["phases"], axis=0, norm="forward"))
        space = factor @ (abs(a) @ (np.pi*m)**2)/(8*intervals**2)
        return sampled.max(axis=0), high.max(axis=1)+space
    f, b = range_x(front), range_x(back)
    low = np.maximum(f[0], b[0])
    high = np.maximum(f[1], b[1])+factor @ depth.sum(axis=2)
    # Propagate absolute residual density through the full DC kernel.
    # Bound every point, including depth, of this positive comparison.
    from .guided_smooth import _tail
    density = test["source_profile_W"][None, :, :]
    watts = density*np.diff(edges)[None, :, None]
    _, static = _project(thermal, length, q.shape[1], modes, [0.], edges)
    temp = static(watts)
    positive = (watts.transpose(0, 2, 1) @ basis.T)*(1.+(m != 0))
    left, right, step, arg = _faces(temp, positive, thermal, 0., length)
    peak = np.maximum(abs(left), abs(right))
    rem = ((abs(arg)*peak+abs(step))/(8-abs(arg))).sum(axis=2)[0]
    def maximum(a):
        values = np.fft.ifft(a[0].real, n=2*intervals, norm="forward").real
        pad = (abs(a[0]) @ (np.pi*m)**2)/(8*intervals**2)
        return values.max(axis=1)+pad+rem
    correction = float(max(maximum(temp+left).max(), maximum(temp+right).max())
                       + _tail(thermal, length, modes, density))
    tail = test["point_tail_K"]
    margin = tail+correction
    fixed = np.stack([np.maximum(0., low-2*tail), high+2*tail])
    full = np.stack([np.maximum(0., low-margin-test["error_K"]), high+margin+test["error_K"]])
    # Use the validated layer-mean tube reduced to the actual error.
    lo, hi = test["tube_K"]
    extra = high.max()+margin-s["radius_K"]
    interval = [float(lo-extra), float(hi+extra)]
    if not np.isfinite(full).all():
        return dict(status="unresolved_depth")
    return dict(status="bounded", fixed_K=fixed, feedback_K=full, interval_K=interval,
                source_correction_K=correction, point_tail_K=tail, mean_error_K=test["error_K"])
