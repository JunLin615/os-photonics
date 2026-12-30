"""Free-space angular collection and coherent helical ports on a vector shell."""
import numpy as np
from scipy.special import sph_harm_y

from .shell_beams import cone
from .vector_shell import solve


def far_field(radiation, theta, phi):
    """Complex theta and phi components in nm at arbitrary nonpolar directions."""
    theta, phi = np.broadcast_arrays(np.asarray(theta, float), np.asarray(phi, float))
    if (not theta.size or not np.all((theta > 0) & (theta < np.pi))
            or not np.isfinite(phi).all()):
        raise ValueError("use finite angles in radians and exclude coordinate poles")
    l, m = np.array([(n, j) for n in range(1, radiation["order"]+1)
                     for j in range(-n, n+1)]).T
    root = np.sqrt(l*(l+1))
    a, b = radiation["U_nm"], radiation["V_nm"]
    result = np.empty((theta.size, 2), complex)
    for i in range(0, len(result), 512):
        sl = slice(i, i+512)
        t = theta.ravel()[sl, None]
        _, g = sph_harm_y(l, m, t, phi.ravel()[sl, None], diff_n=1)
        u = g[..., 0]/root
        v = g[..., 1]/(np.sin(t)*root)
        result[sl, 0], result[sl, 1] = u@a-v@b, v@a+u@b
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite outgoing amplitudes")
    return result.reshape(*theta.shape, 2)


def collect(*, beam, particle, charges, polar, azimuth):
    """Solve one coherent cone and collect at its launch and return planes.

    beam uses shell_beams.cone keywords. particle supplies the remaining
    vector_shell.solve keywords. Port keys are (basis, charge) tuples.
    """
    orders = tuple(charges)
    if (not orders or any(type(j) is not int for j in orders)
            or len(set(orders)) != len(orders) or type(polar) is not int or polar < 2
            or type(azimuth) is not int or azimuth <= 2*max(map(abs, orders))):
        raise ValueError("use distinct integer charges and resolved collection grids")
    source = cone(**beam)
    if azimuth <= 2*max(particle["order"], abs(beam["charge"])):
        raise ValueError("resolve scattered modes and winding at collection")
    row = solve(**source, **particle)
    wavelength = beam["wavelength_nm"]
    power = beam["power_W"]
    cut = np.arcsin(beam["na"])
    norm = np.sqrt(4*np.pi)*np.sin(cut/2)
    v, w = np.polynomial.legendre.leggauss(polar)
    a = np.arange(azimuth)*(2*np.pi/azimuth)

    def zone(left, right):
        theta = left+(v[:, None]+1)*(right-left)/2
        weights = w[:, None]*((right-left)/2)*(2*np.pi/azimuth)*np.sin(theta)
        rays = np.stack([np.sin(theta)*np.cos(a), np.sin(theta)*np.sin(a),
                         np.broadcast_to(np.cos(theta), (polar, azimuth))], axis=-1)
        phase = -(2*np.pi/wavelength)*(rays@beam["focus_nm"])
        return theta, weights, phase

    def hemisphere(reverse):
        t, weights, shift = zone(0, cut)

        def scattered(theta):
            if reverse:
                # Local e_theta is unchanged at -u, e_phi is reversed.
                f = far_field(row["radiation"], np.pi-theta, a+np.pi)*[1, -1]
            else:
                f = far_field(row["radiation"], theta, a)
            return (1j/wavelength)*f

        field = scattered(t)
        if not reverse:
            component = 0 if beam["basis"] == "radial" else 1
            field[..., component] += np.exp(1j*(shift+beam["charge"]*a))/norm
        inside = power*np.sum(weights[..., None]*abs(field)**2)
        outside = 0.
        if cut < np.pi/2:
            t2, weights2, _ = zone(cut, np.pi/2)
            outside = power*np.sum(weights2[..., None]*abs(scattered(t2))**2)
        ports = {}
        for j in orders:
            test = np.exp((1j if reverse else -1j)*(shift+j*a))/norm
            overlap = np.sum((weights*test)[..., None]*field, axis=(0, 1))
            for basis, value in zip(("radial", "azimuthal"), overlap):
                ports[basis, j] = value
        projected = power*sum(abs(value)**2 for value in ports.values())
        return dict(amplitudes=ports, collected_W=inside, hemisphere_W=inside+outside,
                    unprojected_W=inside-projected)

    forward, reverse = hemisphere(False), hemisphere(True)
    gap = power-forward["hemisphere_W"]-reverse["hemisphere_W"]-row["heat_W"]
    if not np.isfinite(gap):
        raise ArithmeticError("nonfinite collection")
    return dict(forward=forward, reverse=reverse, balance_W=gap, solution=row)
