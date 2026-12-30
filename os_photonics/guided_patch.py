"""Continuum harmonic reflected OPD from rectangular front-face loads."""
from math import expm1, isfinite, pi, sqrt, tanh

from .film_loads import _finite, _vector


def _transfer(a, b):
    """Unit-depth compliance and axial overlap of thermal and virtual strain profiles."""
    import numpy as np

    def ratio(x, y):
        return np.divide(x, y, out=np.ones_like(x), where=y != 0)

    def squared_exponential(z):
        return z*ratio(-np.expm1(-z), z)**2

    # a and b have nonnegative real parts. Scale out cosh(a)cosh(b)
    # analytically so thick evanescent layers never require exp(+a).
    smaller = np.where(a.real < b.real, a, b)
    delta = np.where(a.real < b.real, b-a, a-b)
    cross = np.exp(-2*smaller)*squared_exponential(delta)
    cross = np.where(a.real < b.real, -cross, cross)
    norm = (1+np.exp(-2*a))*(1+np.exp(-2*b))
    thermal = (squared_exponential(a+b)+cross)/np.where(a == 0, 1, a)/norm
    # A very small a relative to b cancels the two terms. Evaluate the
    # integrated derivative identity instead in this regime.
    mask = abs(a) < .1*abs(b)
    if np.any(mask):
        x, y = a[mask], b[mask]
        sech = 4*np.exp(-x-y)/norm[mask]
        thermal[mask] = (1-sech-y*ratio(np.tanh(x), x)*np.tanh(y))/(x*x-y*y)
    small = (abs(a)+abs(b)) < 1e-4
    thermal[small] = .5-5*a[small]**2/24-b[small]**2/8
    return thermal, ratio(np.tanh(b), b)


def _tail(size, pump, probe, orders, mu, axial, inertia, heat_scale, force_scale):
    """Bound the two omitted index strips, double-counting their intersection."""
    heat = force = 0.
    h = size[2]
    spans = [[(r[i][1]-r[i][0])/size[i] for i in (0, 1)] for r in (pump, probe)]
    for i, n in enumerate(orders):
        if any(tuple(r[i]) == (0, size[i]) for r in (pump, probe)):
            continue
        step = pi*h/size[i]
        a0 = (n+1)*step
        margin = mu-inertia*(h/a0)**2
        if margin <= 0:
            return None
        beta = sqrt(margin/axial)
        b0 = beta*a0
        # Absolute coefficient products summed over the other axis by
        # Cauchy-Schwarz and Parseval for normalized interval densities.
        other = 1/sqrt(spans[0][1-i]*spans[1][1-i])
        coefficient = 8*other/(pi**2*spans[0][i]*spans[1][i])
        # Convexity bounds the tail sum by the integral starting n+1/2.
        force += coefficient/(2*(n+.5)**2*beta*step*tanh(b0))
        decay = expm1(-2*a0)*expm1(-2*b0)
        heat += 4*coefficient/(3*(n+.5)**3*(1+beta)*step**2*decay)
    heat *= abs(heat_scale)
    force *= abs(force_scale)
    if not isfinite(heat+force):
        raise ValueError("nonfinite modal tail estimate")
    return dict(heat=heat, force=force, joint=heat+force)


def guided_patch(*, size_m, pump_m, probe_m=None, sample_xy_m=None, heat_W, force_N, conductivity_W_mK,
                 capacity_J_m3K, E_Pa, nu, alpha_per_K, density_kg_m3, mass_per_s,
                 frequency_Hz, orders, tail=False, thermal_cap=None, mechanical_cap=None):
    """Return complex reflected heat, force and joint paths (m), exp(+i Omega t).

    Use [[x0,x1],[y0,y1]] rectangles on the z=0 face, normalized total
    absorbed power and +z force, a uniform probe average and inclusive
    maximum cosine orders [nx,ny]. Sides are insulated and shear free.
    Both transverse displacements vanish throughout. Rear axial motion
    and temperature rise are zero. Mass-proportional damping only.
    Instead of probe_m, pass a list of [x,y] coordinates in sample_xy_m
    to return lists of point paths on the front face.
    For a rectangular average, tail=True adds tail_m, a componentwise
    absolute truncation estimate or None if decay cannot be established.
    This excludes floating-point, geometry and model errors.
    thermal_cap adds a conducting coating above the support, including
    thermal storage and contact resistance but no mechanical loading.
    """
    import numpy as np

    if (not _vector(size_m, 3) or min(size_m) <= 0
            or not _vector(orders, 2) or any(type(n) is not int or n < 0 for n in orders)
            or not all(_finite(v) and v > 0 for v in
                       (conductivity_W_mK, capacity_J_m3K, E_Pa, density_kg_m3))
            or not all(map(_finite, (nu, alpha_per_K, heat_W, force_N, mass_per_s, frequency_Hz)))
            or not -1 < nu < .5 or frequency_Hz < 0 or mass_per_s < 0):
        raise ValueError("need physical slab constants, real load amplitudes and nonnegative orders")
    if type(tail) is not bool or (tail and probe_m is None):
        raise ValueError("tail requires a boolean and a rectangular readout")
    if (probe_m is None) == (sample_xy_m is None):
        raise ValueError("choose one probe rectangle or a set of point samples")
    if sample_xy_m is not None:
        if (not isinstance(sample_xy_m, (list, tuple)) or not sample_xy_m
                or any(not _vector(p, 2) or not 0 <= p[0] <= size_m[0] or not 0 <= p[1] <= size_m[1]
                       for p in sample_xy_m)):
            raise ValueError("need front-face sample coordinates in metres")
    for rect in ((pump_m,) if probe_m is None else (pump_m, probe_m)):
        if (not isinstance(rect, (list, tuple)) or len(rect) != 2
                or any(not _vector(r, 2) or not 0 <= r[0] < r[1] <= length
                       for r, length in zip(rect, size_m))):
            raise ValueError("need positive-area rectangles inside the front face")

    def axis(i):
        length = size_m[i]
        k = np.arange(orders[i]+1)*pi/length

        def average(bounds):
            lo, hi = bounds
            if lo == 0 and hi == length:
                return (k == 0).astype(float)
            return np.cos(k*((hi+lo)/2))*np.sinc(k*(hi-lo)/(2*pi))

        weights = (1.+(k != 0))*average(pump_m[i])
        if probe_m is not None:
            return k**2, weights*average(probe_m[i])
        return k**2, weights*np.cos(np.outer(np.asarray(sample_xy_m)[:, i], k))

    x, y, h = size_m
    mu = E_Pa/(2*(1+nu))
    axial = 2*mu*(1-nu)/(1-2*nu)
    omega = 2*pi*frequency_Hz
    kx, px = axis(0)
    ky, py = axis(1)
    k2 = kx[:, None]+ky
    a = h*np.sqrt(k2+1j*omega*capacity_J_m3K/conductivity_W_mK)
    b = h*np.sqrt((mu*k2+density_kg_m3*(-omega**2+1j*omega*mass_per_s))/axial)
    if not mass_per_s and np.any((b.real == 0) & (abs(np.cos(b.imag)) < 1e-12)):
        raise ValueError("unresolved undamped pole")
    thermal, compliance = _transfer(a, b)
    def evaluate(kernel):
        if probe_m is not None:
            return px @ kernel @ py
        # Reuse one contraction for repeated x coordinates on a mesh.
        _, indices, inverse = np.unique(np.asarray(sample_xy_m)[:, 0], return_index=True,
                                        return_inverse=True)
        return np.sum((px[indices] @ kernel)[inverse]*py, axis=1)

    scale = 2*h/(x*y)
    heat_scale = -scale*alpha_per_K*(1+nu)/(1-nu)*heat_W*h/conductivity_W_mK
    force_scale = scale*force_N/axial
    temperatures = {}
    if thermal_cap is not None:
        from .guided_cap import cap_response, layered_response

        if tail or not isinstance(thermal_cap, dict):
            raise ValueError("supply thermal cap without bare-support tail")
        if set(thermal_cap) == {"layers", "source_fractions"}:
            response = layered_response
        elif set(thermal_cap)-{"slices", "source_depth_m", "source_fractions"} == {
                "thickness_m", "conductivity_W_mK", "capacity_J_m3K", "contact_m2K_W"}:
            response = cap_response
        else:
            raise ValueError("unexpected thermal cap fields")
        cap = response(support_argument=a, support_resistance=h/conductivity_W_mK,
                       lateral_per_m2=k2, omega=omega, **thermal_cap)
        thermal *= cap["flux_ratio"]
        for key, name in (("mean_m2K_W", "coating_mean_K"), ("top_m2K_W", "coating_top_K"),
                          ("support_m2K_W", "support_front_K")):
            temp = (heat_W/(x*y))*evaluate(cap[key])
            if not np.isfinite(temp).all():
                raise ValueError("nonfinite coating temperature")
            temperatures[name] = temp.tolist() if probe_m is None else complex(temp)
        if "slices_m2K_W" in cap:
            slices = np.asarray([(heat_W/(x*y))*evaluate(kernel) for kernel in cap["slices_m2K_W"]])
            if not np.isfinite(slices).all():
                raise ValueError("nonfinite coating slices")
            temperatures["coating_slices_K"] = slices.tolist()
    if mechanical_cap is not None:
        from .guided_bond import bond

        if (tail or not isinstance(mechanical_cap, dict) or thermal_cap is None
                or "slices" not in thermal_cap or "thickness_m" in mechanical_cap):
            raise ValueError("mechanical loading requires homogeneous thermal slices without tail")
        th, pr, extensions = bond(lateral=k2, omega=omega, support_m_Pa=compliance*h/axial,
                                  thickness_m=thermal_cap["thickness_m"], **mechanical_cap)
        thermal *= th
        compliance *= pr
        base = (heat_scale*thermal+force_scale*compliance)/2
        changes = np.asarray([evaluate(m) for m in extensions(
            base, force_N/(x*y), thermal_cap["slices"])])
        if not np.isfinite(changes).all():
            raise ValueError("nonfinite layer extension")
        temperatures["extensions_m"] = changes.tolist()
    heat = heat_scale*evaluate(thermal)
    force = force_scale*evaluate(compliance)
    if not np.isfinite([heat, force, heat+force]).all():
        raise ValueError("nonfinite guided response")
    if probe_m is None:
        return dict(heat=heat.tolist(), force=force.tolist(), joint=(heat+force).tolist(), **temperatures)
    result = dict(heat=complex(heat), force=complex(force), joint=complex(heat+force), **temperatures)
    if tail:
        result["tail_m"] = _tail(size_m, pump_m, probe_m, orders, mu, axial,
                                 density_kg_m3*omega**2, heat_scale, force_scale)
    return result
