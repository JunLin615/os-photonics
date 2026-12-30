"""Analytic overlap of two piecewise constant-amplitude, linear-phase triangle fields."""
from fractions import Fraction
from math import cos, fsum, pi, sin, ulp


def _angle(turns):
    # Reduce before rounding to float, even for a large common piston.
    return 2*pi*float(turns-round(turns))


def _phasor(turns):
    angle = _angle(turns)
    return complex(cos(angle), sin(angle))


def _increment(turns):
    angle = _angle(turns)
    return complex(-2*sin(angle/2)**2, sin(angle))


def _edge(turns):
    if not turns:
        return 1.
    theta = 2*pi*float(turns)
    if theta < 1e-12:
        return complex(1., theta/2)
    return _increment(turns)/(1j*theta)


def _triangle(a, b, c):
    """Sorted phase turns. Return complex mean, centered increment and local loss."""
    u, v = b-a, c-a
    if v <= Fraction(1, 16):
        # With the minimum phase removed the averaged exponential has
        # coefficients 2 h_n(i alpha,i beta)/(n+2)! on the unit simplex.
        x, y = 2j*pi*float(u), 2j*pi*float(v)
        prev, h, weight = 0j, 1., 1.
        delta = 0j
        for n in range(1, 17):
            prev, h = h, (x+y)*h-x*y*prev
            weight /= n+2
            delta += weight*h
        phase = _phasor(a)
        return phase*(1+delta), _increment(a)+phase*delta, -2*delta.real-abs(delta)**2
    # Divide by the widest separation. A repeated shorter edge has
    # a well-defined limiting mean of one.
    local = (_phasor(u)*_edge(v-u)-_edge(u))/(1j*pi*float(v))
    mean = _phasor(a)*local
    return mean, mean-1, 1-abs(local)**2


def _coherent(paths, faces, areas, wavelength_nm, aperture_factor, mode_loss, weights=None):
    if weights is None:
        factor = aperture_factor
    else:
        active = [(f, w) for f, w in zip(faces, weights) if w]
        if not active:
            return dict(aperture_factor=aperture_factor, mode_factor=0., mode_loss=1.,
                        coupled_fraction=0., total_loss=1.,
                        coupled_amplitude=[0., 0.], amplitude=None, power=None, loss=None,
                        near_null=None, wavelength_nm=wavelength_nm)
        faces, areas = zip(*active)
        factor = 1-mode_loss if mode_loss < .5 else fsum(areas)**2
    wavelength = Fraction(wavelength_nm)/10**9
    anchor = paths[faces[0][0]]/wavelength
    turns = [p/wavelength-anchor for p in paths]
    cells = [_triangle(*sorted(turns[i] for i in face)) for face in faces]
    area = fsum(areas)

    def weighted(k):
        return complex(fsum(a*c[k].real for a, c in zip(areas, cells))/area,
                       fsum(a*c[k].imag for a, c in zip(areas, cells))/area)

    mean, delta = weighted(0), weighted(1)
    # Total variance of the unit phasor, retaining small differences
    # that disappear when subtracting a rounded power from unity.
    loss = fsum(a*(var+abs(d-delta)**2) for a, (_, d, var) in zip(areas, cells))/area
    amplitude = _phasor(anchor)*mean
    power = abs(mean)**2
    if power < .5:
        loss = 1-power
    else:
        power = 1-loss
    coupled = amplitude*factor**.5
    return dict(amplitude=[amplitude.real, amplitude.imag], power=power,
                loss=loss, aperture_factor=aperture_factor,
                mode_factor=factor, mode_loss=mode_loss, coupled_fraction=factor*power,
                total_loss=mode_loss+factor*loss,
                coupled_amplitude=[coupled.real, coupled.imag],
                near_null=abs(mean) <= 128*ulp(1.), wavelength_nm=wavelength_nm)
