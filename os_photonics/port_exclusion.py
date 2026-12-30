"""Necessary passivity tests for complex wave data with correlated errors."""
from itertools import combinations, product
import numpy as np


def exclude(*, incident, outgoing, input_radius, output_radius, modes, margin,
            frequency_Hz=None, slope_per_Hz=0., local_pairs=False, hidden_input=None,
            hidden_links=()):
    """Columns are drives. Each (input,output) mode has a real coefficient in [-1,1]."""
    x, y = np.asarray(incident, complex), np.asarray(outgoing, complex)
    a, b = np.asarray(input_radius, float), np.asarray(output_radius, float)
    if (x.ndim != 2 or x.shape != y.shape or min(x.shape) < 1 or len(modes) > 12
            or a.shape != (x.shape[1],) or a.shape != b.shape or np.any(a < 0) or np.any(b < 0)
            or not all(np.isfinite(v).all() for v in (x, y, a, b)) or not 0 <= margin < np.inf):
        raise ValueError("invalid waves, uncertainty or numerical margin")
    hidden = None
    if hidden_input is not None:
        hidden = np.asarray(hidden_input, float)
        if hidden.shape != a.shape or not np.all((hidden >= 0) & (hidden < np.inf)):
            raise ValueError("expected an unseen orthogonal input norm bound per drive")
    links = {}
    for i, j, transfer, error in hidden_links:
        if (hidden is None or type(i) is not int or type(j) is not int
                or not 0 <= i < j < len(a) or j in links
                or not np.isscalar(transfer) or not np.isfinite(transfer)
                or not 0 <= error < np.inf):
            raise ValueError("expected one earlier parent per linked hidden input")
        links[j] = (i, complex(transfer), float(error))

    def unseen(z):
        if hidden is None:
            return 0.
        independent = hidden@abs(z)
        if not links:
            return independent
        # Substitute h_j = c h_i + e in sum(z_j h_j), leaves first.
        # No conjugation: z is a complex drive, not an analyzer.
        coeff = z.copy()
        remainder = 0.
        for j in sorted(links, reverse=True):
            i, transfer, error = links[j]
            remainder += error*abs(coeff[j])
            coeff[i] += transfer*coeff[j]
            coeff[j] = 0.
        linked = remainder+hidden@abs(coeff)
        if not np.isfinite(linked):
            raise ArithmeticError("unresolved hidden transfer")
        return min(independent, linked)

    varying = frequency_Hz is not None
    if not 0 <= slope_per_Hz < np.inf or (slope_per_Hz and not varying):
        raise ValueError("expected nonnegative slope and corresponding frequency data")
    if varying:
        freq = np.asarray(frequency_Hz, float)
        if freq.shape != a.shape or not np.all((freq > 0) & (freq < np.inf)):
            raise ValueError("expected one positive frequency per trial")
        # S_j and S_anchor are contractions, so their distance is at most two.
        anchors = np.unique(freq)
        price = np.minimum(2., slope_per_Hz*abs(freq[:, None]-anchors))
    shifts = []
    for pair in modes:
        dx, dy = [np.asarray(v, complex) for v in pair]
        if any(t.shape != x.shape or not np.isfinite(t).all() for t in (dx, dy)):
            raise ValueError("invalid input/output calibration mode")
        shifts.append((dx, dy))
    # Test both negative Gram directions and dependencies of measured inputs.
    _, vectors = np.linalg.eigh(x.conj().T@x-y.conj().T@y)
    _, _, vh = np.linalg.svd(x, full_matrices=True)
    signs = np.array(list(product((-1., 1.), repeat=len(shifts))))
    if varying:
        # Column norms at each common calibration corner. The independent
        # incident error passes through S_j directly at cost a_j only.
        sizes = np.broadcast_to(np.linalg.norm(x, axis=0), (1, len(a)))
        if shifts:
            dx = np.array([u for u, v in shifts])
            sizes = np.column_stack([np.linalg.norm(x[:, j]+signs@dx[:, :, j], axis=1)
                                     for j in range(len(a))])
        if hidden is not None:
            sizes = np.hypot(sizes, hidden)

    def candidates():
        yield from vectors.T
        yield from vh.conj()
        if local_pairs:
            for j, k in combinations(range(x.shape[1]), 2):
                # Almost repeated inputs can be hidden by other drives
                # when the global null space is multidimensional.
                _, _, basis = np.linalg.svd(x[:, [j, k]], full_matrices=True)
                z = np.zeros(x.shape[1], complex)
                z[[j, k]] = basis[-1].conj()
                yield z

    best = None
    for z in candidates():
        u, v = x@z, y@z
        norm = np.linalg.norm(v)
        if norm == 0:
            continue
        axis = v/norm
        missing = unseen(z)
        raw = norm-np.hypot(np.linalg.norm(u), missing)
        values = np.array([raw])
        if shifts:
            inputs = np.array([dx@z for dx, dy in shifts])
            projected = np.array([np.vdot(axis, dy@z).real for dx, dy in shifts])
            values = norm+signs@projected-np.hypot(np.linalg.norm(u+signs@inputs, axis=1), missing)
        independent = (a+b)@abs(z)
        if varying:
            # For any single fixed anchor the margin is concave in the
            # common coefficients. Maximize only after minimizing over them.
            gaps = (values[:, None]-(sizes*abs(z))@price).min(0)-independent
            index = int(np.argmax(gaps))
            gap = float(gaps[index])
        else:
            gap = float(values.min()-independent)
        if not np.isfinite(gap):
            raise ArithmeticError("unresolved contrast")
        if best is None or gap > best["gap"]:
            best = dict(gap=gap, drive=z, analyzer=axis, nominal_gap=float(raw))
            if varying:
                best.update(anchor_Hz=float(anchors[index]), slope_per_Hz=slope_per_Hz)
    status = "excluded" if best and best["gap"] > margin else "unresolved"
    return dict(status=status, witness=best)
