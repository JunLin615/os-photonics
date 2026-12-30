"""Local periodic heat feedback bounds in the sup norm, excluding roundoff."""
from .film_loads import _finite
from .guided_feedback import pump_jacobian, thermal_matrix
from .guided_range import film_range


class _Disk:
    def __init__(self, center, radius=0.):
        self.c, self.r = center, radius

    def __add__(self, b):
        return _Disk(self.c+b.c, self.r+b.r)

    def __neg__(self):
        return _Disk(-self.c, self.r)

    def __mul__(self, b):
        radius = self.r*(abs(b.c)+b.r)+abs(self.c)*b.r
        return _Disk(self.c*b.c, radius)

    def inverse(self):
        import numpy as np
        if np.any(abs(self.c) <= self.r):
            raise ArithmeticError("disk contains zero")
        return _Disk(1/self.c, self.r/(abs(self.c)*(abs(self.c)-self.r)))

    def conj(self):
        import numpy as np
        return _Disk(np.conj(self.c), self.r)

    def real(self):
        import numpy as np
        return _Disk(np.real(self.c), self.r)

    def exponential(self):
        import numpy as np
        center = np.exp(self.c)
        return _Disk(center, abs(center)*np.expm1(self.r))

    def upper(self):
        return abs(self.c)+self.r


class _Jet:
    """Value disk and a row of derivative disks."""
    def __init__(self, value, gradient=_Disk(0.)):
        self.v, self.g = value, gradient

    def __add__(self, b):
        return _Jet(self.v+b.v, self.g+b.g)

    def __neg__(self):
        return _Jet(-self.v, -self.g)

    def __mul__(self, b):
        return _Jet(self.v*b.v, self.g*b.v+self.v*b.g)

    def inverse(self):
        v = self.v.inverse()
        return _Jet(v, -v*v*self.g)

    def exponential(self):
        v = self.v.exponential()
        return _Jet(v, v*self.g)

    def flux(self, h):
        return _Jet((self.v*h.v.conj()).real(),
                    (self.g*h.v.conj()+self.v*h.g.conj()).real())


def _integral(e, h, n, step):
    """Power lost in a layer by integrating the two traveling waves.

    e and h are at the rear interface. step is i*k0*d. For real
    temperature inputs project the complex index disk onto both axes
    and retain the respective real and imaginary temperature slopes.
    """
    half = _Jet(_Disk(.5))
    minus_i = _Jet(_Disk(-1j))
    phase = step*n*half
    a = half*(e+h*n.inverse())*(-phase).exponential()
    b = half*(e+-(h*n.inverse()))*phase.exponential()
    nr = _Jet(n.v.real(), n.g.real())
    ni = _Jet((minus_i*n).v.real(), (minus_i*n).g.real())
    x, y = step*nr, step*minus_i*ni
    two_sinh = y.exponential()+-(-y).exponential()
    two_sin = minus_i*(x.exponential()+-(-x).exponential())
    direct = nr*two_sinh*(a.flux(a)+b.flux(b))
    cross = _Jet(_Disk(2.))*ni*two_sin*a.flux(b)
    return direct+cross


def _loss(pump, temperature, radius, integral=False):
    """Vacuum-side absorption and derivatives over real temperature boxes."""
    import numpy as np
    count = temperature.shape[1]
    dn = complex(pump["dn_dK"], pump["dk_dK"])
    index = complex(*pump["n"])+dn*(temperature-pump["reference_K"])
    basis = np.eye(count)*dn
    step = _Jet(_Disk(2j*np.pi*pump["thickness_nm"]/(count*pump["wavelength_nm"])))
    half = _Jet(_Disk(.5))
    e, h = _Jet(_Disk(1.)), _Jet(_Disk(pump["substrate_n"]))
    last = e.flux(h)
    layers = []
    for j in reversed(range(count)):
        n = _Jet(_Disk(index[:, j:j+1], abs(dn)*radius[:, j:j+1]), _Disk(basis[j]))
        if integral:
            layers.append(_integral(e, h, n, step))
        p = step*n
        left, right = (-p).exponential(), p.exponential()
        c, s = half*(left+right), half*(left+-right)
        e, h = c*e+s*n.inverse()*h, c*h+s*n*e
        if not integral:
            flux = e.flux(h)
            layers.append(flux+-last)
            last = flux
    incident = half*(e+h)
    normalization = incident.flux(incident).inverse()
    return [layer*normalization for layer in reversed(layers)]


def feedback_bound(*, thermal, power_W, frequency_Hz, bath_K, pump, incident_W, peak_W,
                   phases, radius_K, subdivisions, pump_strip=None):
    """Test a ball around a prescribed Fourier solution of the full-face model.

    The pump uses cell means. The result covers a local periodic fixed
    point of that model only. A failed sufficient condition is unresolved.
    """
    import numpy as np

    if pump_strip is not None and (not _finite(pump_strip) or pump_strip <= 0):
        raise ValueError("need positive pump strip half-width in radians")
    if (not _finite(incident_W) or not _finite(peak_W) or incident_W < abs(peak_W)
            or not _finite(radius_K) or radius_K <= 0
            or not np.isclose(pump["thickness_nm"]*1e-9, thermal["cap"]["thickness_m"], atol=0, rtol=1e-12)):
        raise ValueError("check pump power, temperature radius and common thickness")
    envelope = film_range(thermal=thermal, power_W=power_W, frequency_Hz=frequency_Hz,
                          bath_K=bath_K, valid_K=pump["valid_K"], subdivisions=subdivisions,
                          phases=phases)
    lower, upper = envelope["interval_K"]
    low, high = pump["valid_K"]
    if lower-radius_K < low or upper+radius_K > high:
        return dict(status="unresolved_range")
    p = np.asarray(power_W, complex)
    # Reuse the passive pump validation independently of the disk arithmetic.
    pump_jacobian(**pump, temperature_K=np.full(p.shape[1], pump["reference_K"]))
    g = np.array([thermal_matrix(**thermal, frequency_Hz=j*frequency_Hz)[0] for j in range(len(p))])
    t = np.einsum("ijk,ik->ij", g, p)
    bounds = _power_defect(pump, t, p, bath_K, incident_W, peak_W, phases, radius_K, pump_strip)
    if bounds["status"] != "bounded":
        return bounds
    defects, derivatives = bounds["power_error_W"], bounds["row_sum_W_K"]
    # Positive thermal convolution has the DC row sums as L-infinity gains.
    # The DC top row dominates every point for nonnegative layer inputs.
    top = thermal_matrix(**thermal, frequency_Hz=0.)[1].real
    gain, residual = float(top @ derivatives), float(top @ defects)
    if not np.isfinite([gain, residual]).all():
        return dict(status="unresolved_disk")
    ok = gain < 1 and residual <= (1-gain)*radius_K
    return dict(status="local" if ok else "unresolved", gain=gain, residual_K=residual,
                power_error_W=np.array(defects), row_sum_W_K=np.array(derivatives),
                error_K=residual/(1-gain) if ok else None)


def _power_defect(pump, t, p, bath_K, incident_W, peak_W, phases, radius_K, pump_strip, integral=False):
    """Bound pump power residuals around supplied mean temperature series."""
    import numpy as np

    modes = np.arange(len(p), dtype=float)[:, None]
    half = np.pi/phases

    def series(a):
        values = np.fft.irfft(a, n=phases, axis=0, norm="forward")
        derivative = np.fft.irfft(1j*modes*a, n=phases, axis=0, norm="forward")
        spread = 2*half*np.sum(modes**2*abs(a), axis=0)
        return values, _Disk(derivative, spread)
    temp, dt = series(t)
    heat, dq = series(p)
    window = half*dt.upper()+radius_K
    # The global envelope independently confines temperatures. Restrict
    # the domain of the real mean-value argument to this valid segment.
    try:
        layers = _loss(pump, bath_K+temp, window, integral)
    except ArithmeticError:
        return dict(status="unresolved_disk")
    angles = np.arange(phases)*2*half
    illumination = _Disk(incident_W+peak_W*np.cos(angles), half*abs(peak_W))
    slope = _Disk(-peak_W*np.sin(angles), half*abs(peak_W))
    defects, derivatives, nodes = [], [], []
    for j, layer in enumerate(layers):
        term = layer.g*dt
        chain = _Disk(term.c.sum(axis=1), term.r.sum(axis=1))
        ds = slope*_Disk(layer.v.c[:, 0], layer.v.r[:, 0])+illumination*chain
        error = ds+-_Disk(dq.c[:, j], dq.r[j])
        center = illumination.c*layer.v.c[:, 0]-heat[:, j]
        nodes.append(center)
        defects.append(np.max(abs(center)+half*error.upper()))
        derivatives.append(np.max(illumination.upper()*layer.g.upper().sum(axis=1)))

    if pump_strip is not None:
        # On complex phase z replace conjugates by conj(f(conj(z))).
        # Both terms of a symmetrized real flux have conjugate disk
        # centers and the same radius. Thus _loss also bounds this
        # analytic extension when expanded about the real DC state.
        spread = 2*np.cosh(modes[1:, 0]*pump_strip) @ abs(t[1:])
        try:
            analytic = _loss(pump, bath_K+t[:1].real, spread[None, :])
        except ArithmeticError:
            return dict(status="unresolved_strip")
        maximum = np.array([layer.v.upper().item() for layer in analytic])
        maximum *= incident_W+abs(peak_W)*np.cosh(pump_strip)
        # q has strictly sub-Nyquist degree. Count omitted pump modes
        # once for their true values and once for folding into the DFT.
        tail = 4*maximum*np.exp(-((phases+1)//2)*pump_strip)/(-np.expm1(-pump_strip))
        sampled = np.fft.fft(nodes, axis=1, norm="forward")
        defects = abs(sampled).sum(axis=1)+tail

    return dict(status="bounded", power_error_W=np.asarray(defects), row_sum_W_K=np.asarray(derivatives))
