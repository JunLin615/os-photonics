"""Reciprocal launch/return ports with distinct heat and missing-light operators."""
import numpy as np

from .shell_beams import cone
from .shell_ports import far_field
from .vector_shell import solve


def pair_waves(beam, coefficients):
    """Superpose the launch pupil and its time reverse at the same power scale."""
    c = np.asarray(coefficients, complex)
    if c.shape != (2,) or not abs(np.linalg.norm(c)-1) <= 1e-12:
        raise ValueError("expected unit complex pair")
    source = cone(**beam)
    u, field = source["waves"]
    source["waves"] = (np.vstack([u, -u]), np.vstack([c[0]*field, c[1]*field.conj()]))
    return source


def _gram(field, weights):
    a = field.reshape(-1, 2)
    return a.conj().T@(weights.reshape(-1, 1)*a)


def response(*, beam, particle, polar, azimuth, local_heat=False):
    """Return dimensionless two-port S and Hermitian heat and uncollected fractions.

    particle omits samples and illumination. Outputs are in the time-reversed
    basis (back toward each input). Inputs with unit squared norm carry
    beam['power_W'] watts in total.
    """
    if type(local_heat) is not bool:
        raise ValueError("local_heat must be boolean")
    if (type(polar) is not int or polar < 2 or type(azimuth) is not int
            or azimuth <= 2*max(particle["order"], abs(beam["charge"]))):
        raise ValueError("resolve pupil and angular modes")
    rows = [solve(**particle, **pair_waves(beam, column), samples=True) for column in np.eye(2)]
    wavelength = beam["wavelength_nm"]
    k = 2*np.pi/wavelength
    cut = np.arcsin(beam["na"])
    norm = np.sqrt(4*np.pi)*np.sin(cut/2)
    component = 0 if beam["basis"] == "radial" else 1
    # Integrate heat without dividing by local field intensity, which can
    # vanish for one input. The solver sample order is core then shell.
    rule = rows[0]["samples"]
    p = rule["points_nm"]
    if not np.array_equal(p, rows[1]["samples"]["points_nm"]):
        raise ArithmeticError("inconsistent quadrature")
    r = particle["radial"]
    shell = p[len(p)//2:].reshape(r, -1, 3)/particle["radius_nm"]
    indices = np.r_[np.full(len(p)//2, particle["core"], complex),
                    np.asarray(particle["shell_index"](shell)).ravel()]
    volume = rule["weights_nm3"]*k*(indices**2).imag/wavelength**2
    E = np.stack([v["samples"]["electric"] for v in rows], axis=-1)
    heat = _gram(E, np.repeat(volume, 3))
    S = np.empty((2, 2), complex)
    outside = np.zeros((2, 2), complex)
    v, w = np.polynomial.legendre.leggauss(polar)
    a = np.arange(azimuth)*(2*np.pi/azimuth)
    for left, right in [(0, cut), (cut, np.pi/2)]:
        if left == right:
            continue
        theta = left+(v[:, None]+1)*(right-left)/2
        weights = w[:, None]*((right-left)/2)*(2*np.pi/azimuth)*np.sin(theta)
        measure = np.broadcast_to(weights[..., None], (polar, azimuth, 2))
        rays = np.stack([np.sin(theta)*np.cos(a), np.sin(theta)*np.sin(a),
                         np.broadcast_to(np.cos(theta), (polar, azimuth))], axis=-1)
        phase = beam["charge"]*a-k*(rays@beam["focus_nm"])
        for port in (0, 1):
            t, phi = (np.pi-theta, a+np.pi) if port == 0 else (theta, a)
            field = (1j/wavelength)*np.stack([far_field(row["radiation"], t, phi)
                                             for row in rows], axis=-1)
            if port == 0:
                field[:, :, 1, :] *= -1
            if left == 0:
                mode = np.exp((2*port-1)*1j*phase)/norm
                field[:, :, component, 1-port] += mode
                selected = field[:, :, component, :]
                S[port] = np.sum((weights*mode.conj())[..., None]*selected, axis=(0, 1))
                selected -= mode[..., None]*S[port]
            outside += _gram(field, measure)
    if not all(np.isfinite(v).all() for v in (S, heat, outside)):
        raise ArithmeticError("nonfinite response")
    extra = {}
    if local_heat:
        # Local Gram matrices include volume weights. Coherent off-diagonals
        # keep the interference term for arbitrary input superpositions.
        gram = E.conj().transpose(0, 2, 1)@E
        extra["local_heat"] = dict(points_nm=p, fraction=volume[:, None, None]*gram)
    return dict(S=S, absorption=heat, uncollected=outside, **extra,
                balance=float(np.linalg.norm(np.eye(2)-S.conj().T@S-heat-outside, 2)),
                reciprocity=float(abs(S[0, 1]-S[1, 0])),
                far_nm=np.stack([row["far_nm"] for row in rows], axis=-1))
