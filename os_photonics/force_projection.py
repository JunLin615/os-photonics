"""Choose candidate sign-test weights. Replay via conditional_force.upper."""
from copy import deepcopy

import numpy as np
from scipy.optimize import linprog
from flint import ctx

from .conditional_force import calc, pair, value, upper


def propose(*, study, counter, irradiance_W_m2, common_amplitude_error,
            common_phase_deg, directions=64, inverse_gain=False):
    """First-order support LP with real coordinates for complex weights.

    Same study format as conditional_force.upper. Proposal only. No
    certification from the polygonal approximation or optimization.
    """
    if type(directions) is not int or directions < 4 or directions % 4:
        raise ValueError("use a positive multiple of four directions")
    s = deepcopy(study)
    rows = s["readings"]
    count = len(rows)
    if not 1 <= count <= 64:
        raise ValueError("expected 1–64 complex readings")
    for row in rows:
        row["weight"] = [1, 0]
    q = dict(study=s, counter=counter, irradiance_W_m2=irradiance_W_m2,
             common_amplitude_error=common_amplitude_error, common_phase_deg=common_phase_deg)
    upper(**q, multiplier_N=0)  # Validate the same study domain as the replay.
    with ctx.workprec(192):
        probes = [calc(q, value(0), [j], False) for j in range(6)]
        signal = np.array([complex(v[0])*count for v in probes[0][2]])
        observed = np.array([complex(pair(row["observed"])) for row in rows])
        slopes = np.array([[complex(v[1])*count for v in p[2]] for p in probes])
        force = np.array([float(p[0][1].real) for p in probes])*1e22

    # Affine row vectors below act on (1, Re(w), Im(w)).
    unit = np.eye(1+2*count)
    weights = unit[1:count+1]+1j*unit[count+1:]
    objective = ((signal-observed)@weights).real*1e4
    grad = force[:, None]*unit[0]+(slopes@weights).real*1e4
    terms = [grad[0], grad[1]+1j*grad[2], *grad[3:]]
    gain_center = observed if inverse_gain else signal
    for group in sorted({r["group"] for r in rows}):
        selected = [i for i, row in enumerate(rows) if row["group"] == group]
        terms.append((gain_center[selected]@weights[selected])*float(s["gain_error"])*1e4)
    drift = float(s["differential_offset_deg"])/float(s["offset_limit_deg"])
    scalar = sum(float(s[key]) for key in ("error", "margin", "observation_error"))
    for i, w in enumerate(weights):
        terms.append(w*(scalar+float(s["differential_gain"])*abs(signal[i]))*1e4)
        terms.append((w*slopes[3, i]).real*drift*1e4)

    # Each extra variable bounds the sampled real projections of one term.
    phases = np.exp(2j*np.pi*np.arange(directions)/directions)
    support = np.real(np.array(terms)[:, None, :]*phases[None, :, None])
    support = support.reshape(-1, 1+2*count)
    blocks = np.repeat(np.eye(len(terms)), directions, axis=0)
    result = linprog(np.r_[objective[1:], np.ones(len(terms))],
                     A_ub=np.column_stack((support[:, 1:], -blocks)), b_ub=-support[:, 0],
                     bounds=[(None, None)]*(2*count)+[(0, None)]*len(terms), method="highs")
    if not result.success:
        raise ArithmeticError(result.message)
    w = result.x[:count]+1j*result.x[count:2*count]
    norm = sum(abs(w))
    if not np.isfinite(norm) or not norm > 0:
        raise ArithmeticError("zero or nonfinite projection")
    return dict(weights=[[str(float(z.real)), str(float(z.imag))] for z in w/norm],
                multiplier_N=str(float(norm*1e-18)))
