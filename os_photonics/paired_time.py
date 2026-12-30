"""Joint trigger shifts for synchronous groups of asynchronous thermal exposures."""
from collections import deque
from itertools import permutations
from math import pi, isfinite, ulp
import cmath

import numpy as np
from scipy.optimize import linprog

from .heat_windows import _prepare
from .timed_gain import _restrict


def _model(data, center, half):
    """Linearize the AC signal, enclosing all products omitted by truncation."""
    c = complex(*center[:2])
    r = np.linalg.norm(half[:2])
    rows, rhs, margins = [], [], []
    for frames, slope in data:
        gain = 1+slope*center[2]
        dg = abs(slope)*half[2]
        spread = gain*r+dg*(abs(c)+r)
        terms = []
        for i, (v, y, error, _) in enumerate(frames, 3):
            z = v*cmath.exp(1j*center[i])
            nominal = z*c*gain
            a = np.zeros_like(center)
            a[:3] = [z.real*gain, -z.imag*gain, (z*c).real*slope]
            a[i] = -nominal.imag
            guard = 512*ulp(max(1., abs(y), abs(nominal), abs(z)*spread))
            remainder = abs(z)*(dg*r+spread*half[i])+abs(nominal)*half[i]**2/2
            terms.append((a*half, y-nominal.real, error, remainder+guard))
        # For some common DC, every lower endpoint must be below every upper.
        for (a, b, e, h), (u, v, f, g) in permutations(terms, 2):
            scale = max(e+f, 1e-12)
            rows.append((u-a)/scale)
            rhs.append((v-b+e+f)/scale)
            margins.append((h+g)/scale)
    return np.asarray(rows), np.asarray(rhs), np.asarray(margins)


def _candidate(a, b, margin):
    """Minimize the largest nominal violation. Verify any separating dual."""
    n = a.shape[1]
    opt = linprog(np.r_[np.zeros(n), 1.], A_ub=np.column_stack([a, -np.ones(len(b))]),
                  b_ub=b, bounds=[(-1, 1)]*n+[(None, None)], method="highs")
    if not opt.success:
        return np.zeros(n)
    weights = np.maximum(0., -opt.ineqlin.marginals)
    weights /= max(1., weights.sum())
    # Min over the unit box of weights @ (A x - b - margin).
    gap = -weights@(b+margin)-np.sum(abs(weights@a))
    scale = weights@(abs(b)+margin+abs(a).sum(axis=1))
    if gap > 1e-10*(1+scale):
        return None
    return np.clip(opt.x[:-1], -1., 1.)


def _verify(data, box, trial, observed, omega):
    if not all(a <= v <= b for v, (a, b) in zip(trial, box)):
        return None
    c, t = complex(*trial[:2]), float(trial[2])
    if _restrict((t, t), observed) is None:
        return None
    shifts = trial[3:]/omega
    results = []
    for frames, slope in data:
        offsets = []
        for (v, y, e, limit), shift in zip(frames, shifts):
            if abs(shift*omega) > limit:
                return None
            val = (v*c*(1+slope*t)*cmath.exp(1j*omega*shift)).real
            guard = 256*ulp(max(1., abs(y), abs(val)))
            offsets.append((y-val, e-guard))
        lo = max(y-e for y, e in offsets)
        hi = min(y+e for y, e in offsets)
        if not lo < hi:
            return None
        dc = lo/2+hi/2
        if any(abs(dc-y) >= e for y, e in offsets):
            return None
        results.append(dict(dc_K=dc, shifts_s=shifts.tolist(), residuals_K=[dc-y for y, _ in offsets]))
    return dict(status="witnessed", multiplier=trial[:2].tolist(), eta=t, channels=results)


def infer(*, frequency_Hz, channels, real, imag, eta, budget, calibrations=()):
    """As timed_gain.infer, with one shared trigger shift per frame index."""
    f = float(frequency_Hz)
    axes = [tuple(map(float, pair)) for pair in (real, imag, eta)]
    if (not 0 < f < np.inf or type(budget) is not int or budget < 1 or not channels
            or not all(-np.inf < a <= b < np.inf for a, b in axes)):
        raise ValueError("expected frequency, channels, finite intervals and positive budget")
    data = [(_prepare(f, channel), float(channel["slope"])) for channel in channels]
    count = len(data[0][0])
    if count < 2 or not all(len(rows) == count and isfinite(s) and min(1+s*t for t in axes[2]) > 0
                            for rows, s in data):
        raise ValueError("use positive gains and matching frame counts of at least two")
    observed = [tuple(map(float, row)) for row in calibrations]
    axes[2] = _restrict(axes[2], observed)
    if axes[2] is None:
        return dict(status="incompatible", reason="calibration", boxes=0, pending=0)
    limits = [min(rows[i][3] for rows, _ in data) for i in range(count)]
    queue = deque([np.array(axes+[(-v, v) for v in limits])])
    terminal = visited = 0
    while queue and visited < budget:
        box = queue.popleft()
        visited += 1
        mid = box[:, 0]/2+box[:, 1]/2
        half = np.max(abs(box-mid[:, None]), axis=1)
        a, b, margin = _model(data, mid, half)
        point = _candidate(a, b, margin)
        if point is None:
            continue
        for trial in (np.clip(mid+half*point, box[:, 0], box[:, 1]), mid):
            out = _verify(data, box, trial, observed, 2*pi*f)
            if out:
                return dict(out, boxes=visited)
        sensitivity = abs(a).max(axis=0)
        candidates = [(sensitivity[i], half[i], i) for i, (lo, hi) in enumerate(box)
                      if lo < mid[i] < hi]
        if not candidates:
            terminal += 1
            continue
        i = max(candidates)[2]
        for j in (0, 1):
            part = box.copy()
            part[i, j] = mid[i]
            queue.append(part)
    pending = len(queue)+terminal
    return dict(status="unresolved" if pending else "incompatible", boxes=visited, pending=pending)
