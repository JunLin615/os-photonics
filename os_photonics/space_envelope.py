"""Continuous complex envelopes and paraxial return images at a translating film."""
import json
import sys

import numpy as np

from .space_guide import _complex, _pairs, _real
from .space_paths import C, _grid
from .space_registration import state_on_grid
from .space_spectrum import _Screen

_SPEED = C*1e6  # nm/s


def _propagator(shape, pitch, wave, distance):
    fy, fx = [np.fft.fftfreq(n, pitch) for n in shape]
    H = np.exp(-1j*np.pi*wave*distance*(fy[:, None]**2+fx**2))
    axes = (-3, -2)

    def propagate(u):
        return np.fft.ifft2(np.fft.fft2(u, axes=axes)*H[..., None], axes=axes)

    return propagate


def _source(pulses, shape):
    profiles = []
    for pulse in pulses:
        count = len(pulse["time_s"])
        t = _real(pulse["time_s"], (count,))
        x = _complex(pulse["envelope"], (count,))
        if count < 3 or np.any(np.diff(t) <= 0) or x[0] or x[-1]:
            raise ValueError("need increasing times and zero complex endpoints")
        profiles.append((t, x, _complex(pulse["xy_sqrt_W"], (*shape, 2))))
    knots = np.unique(np.concatenate([t for t, _, _ in profiles]))
    field = sum(np.interp(knots, t, x)[:, None, None, None]*u for t, x, u in profiles)
    return knots, field


def _integral(left, right, width):
    # Integral of a complex linear interpolant's squared modulus.
    return width*(abs(left+right)**2/4+abs(right-left)**2/12)


def _image(knots, field, delay, stretch, propagate, axes, gates, phase_rate, fields):
    # Each component has its own clock. Factor out the spatially uniform
    # carrier shift before interpolation and transverse propagation.
    arrival = delay+stretch*knots[:, None, None, None]
    if not np.isfinite(arrival).all() or np.any(np.diff(arrival, axis=0) <= 0):
        raise ValueError("unresolved arrival clock, use a closer time origin")
    cuts = np.unique(np.concatenate((gates.ravel(), arrival.ravel())))
    shape = delay.shape[:-1]
    total = np.zeros(shape)
    frames = np.zeros((len(gates), *shape))
    samples = []
    flat = field.reshape(len(knots), -1)
    cols = np.arange(flat.shape[1])
    shifts = delay.ravel()
    for i, t in enumerate(cuts):
        source = (t-shifts)/stretch
        j = (np.searchsorted(knots, source)-1).clip(0, len(knots)-2)
        w = ((source-knots[j])/(knots[j+1]-knots[j])).clip(0., 1.)
        local = ((1-w)*flat[j, cols]+w*flat[j+1, cols]).reshape(delay.shape)
        u = propagate(np.einsum("...px,...p->...x", axes, local))
        if fields:
            samples.append(_pairs(u))
        if i:
            energy = _integral(previous, u, t-cuts[i-1]).sum(-1)
            total += energy
            frames[(gates[:, 0] <= cuts[i-1]) & (t <= gates[:, 1])] += energy
        previous = u
    out = dict(cell_J=total.tolist(), gate_cell_J=frames.tolist(), energy_J=total.sum(),
               gate_J=frames.sum((1, 2)).tolist(), phase_rate_rad_s=phase_rate,
               intervals=len(cuts)-1)
    if fields:
        out.update(time_s=cuts.tolist(), baseband_xy_sqrt_W=samples)
    return out


def solve(*, pulses, pitch_nm, face, velocity_m_s, sensor_z_nm, gates_s=(), fields=False):
    """One vacuum incident port, one constant velocity, arbitrary coherent source profiles."""
    if not pulses or len(face["table"]) != 1 or "network" in face:
        raise ValueError("need pulses and one fixed optical table row without feedback")
    row = face["table"][0]
    pitch, z, end, wave, velocity = _real(
        [pitch_nm, face["z_nm"], sensor_z_nm, row["wavelength_nm"], velocity_m_s], (5,))
    beta = velocity/(C*1e-3)
    if min(pitch, wave, z, end-z) <= 0 or abs(beta) >= 1:
        raise ValueError("need positive pitch, wavelength, gaps and subluminal motion")
    shape = np.shape(pulses[0]["xy_sqrt_W"])[:2]
    if len(shape) != 2 or min(shape) < 1:
        raise ValueError("need a nonempty rectangular field")
    gates = _real(gates_s, (len(gates_s), 2)) if len(gates_s) else np.empty((0, 2))
    if np.any(gates[:, 0] >= gates[:, 1]):
        raise ValueError("need positive gate durations")
    knots, source = _source(pulses, shape)
    state = {}
    if "state" in face:
        state = state_on_grid(shape, pitch, len(face["thickness_nm"]), **face["state"])
        if np.min(state["coverage"]) < 1-1e-10:
            raise ValueError("incomplete surface map")
    screen = _Screen(face, row, _grid(*shape, pitch), state, True, pitch, beta)
    depth = (z+screen.sag)[..., None]
    delay = np.asarray(screen.info["delay_sp_s"])
    for t, residence in ((knots[0], 0.), (knots[-1], delay)):
        position = (depth+beta*_SPEED*t)/(1-beta)+beta*_SPEED*residence
        if np.any((position <= 0) | (position >= end)):
            raise ValueError("film leaves the instrument during illumination")

    width = np.diff(knots)[:, None, None, None]
    incident = _integral(source[:-1], source[1:], width).sum()
    face_plane = _propagator(shape, pitch, wave, z)
    u = np.einsum("yxpa,tyxa->tyxp", screen.axes, face_plane(source))
    energy = _integral(u[:-1], u[1:], width).sum(0)
    clipped = energy[screen.mask].sum()
    energy[screen.mask] = 0.
    u[:, screen.mask] = 0.
    heat = (1-beta)*np.einsum("yxp,yxpl->lyx", energy, screen.Q[..., 0, 0].real)
    stretch = (1+beta)/(1-beta)
    k = 2*np.pi/wave
    common = u*np.exp(-1j*k*beta*_SPEED*delay)
    reflected = _image(knots, common*screen.S[..., 0, 0]*
                       np.exp(2j*k*depth/(1+beta))/stretch,
                       (1+stretch)*depth/_SPEED+(1+beta)*delay, stretch,
                       face_plane, screen.axes, gates, 2*k*beta*_SPEED/(1+beta), fields)
    transmitted = _image(knots, common*screen.S[..., 1, 0]*np.exp(1j*k*end),
                         end/_SPEED+(1-beta)*delay, 1.,
                         _propagator(shape, pitch, wave, end-z), screen.axes, gates, 0., fields)
    work = beta*(energy*(1+(abs(screen.S[..., 0, 0])**2/stretch
                            -abs(screen.S[..., 1, 0])**2))).sum()
    residual = (incident-clipped-heat.sum()-work-reflected["energy_J"]-transmitted["energy_J"])
    return dict(status="solved", incident_J=incident, clipped_J=clipped, mechanical_J=work,
                layer_cell_J=heat.tolist(), heat_J=heat.sum(), residual_J=residual,
                reflection=reflected, transmission=transmitted, gates_s=gates.tolist(),
                response=screen.info)


def example():
    """Synthetic overlapping optical pulses on a tilted, weakly absorbing film."""
    x = np.arange(-8, 9)
    field = _pairs(np.stack((np.exp(-(x/3)**2), np.zeros_like(x)), -1)[None])
    pulses = [dict(time_s=[t, t+1e-12, t+2e-12], xy_sqrt_W=field,
                   envelope=[[0, 0], peak, [0, 0]])
              for t, peak in [(0., [1., 0.]), (5e-13, [-.5, .3])]]
    face = dict(z_nm=80000., slope_xy=[.02, 0.], center_xy_nm=[0., 0.],
                radius_nm=15000., thickness_nm=[100.],
                table=[dict(wavelength_nm=600., nk=[[1.5, .02]], delay_sp_s=[1e-15]*2)])
    return dict(pulses=pulses, face=face, sensor_z_nm=150000., pitch_nm=2000.,
                velocity_m_s=3., gates_s=[[0., 1.4e-12], [1.4e-12, 4e-12]])


if __name__ == "__main__":
    print(json.dumps(example() if sys.argv[1:] == ["--example"] else solve(**json.load(sys.stdin)),
                     allow_nan=False))
