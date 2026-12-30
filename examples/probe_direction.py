"""Two initial bias modes and arbitrary drift direction. #7 8234746981."""
import json
from itertools import combinations, product
import numpy as np
from scipy.linalg import block_diag
from scipy.optimize import lsq_linear
from probe_drift_plan import predictions, airy
from os_photonics.drift_direction import compare


def study():
    def corr(n, rho):
        j = np.arange(n)
        return rho**abs(j[:, None]-j)

    phi = np.arange(4096)*(2*np.pi/4096)
    for n in (2, 3, 4, 5):
        for train, held in product(combinations((400, 510, 565, 600, 810), n),
                                   ((460, 720, 900), (900, 460, 720))):
            waves = np.array(train+held)
            p = predictions(waves)
            ref = airy(waves[:, None], np.arange(1, 5)*150).T
            cov = block_diag(corr(n, .8), corr(3, -.6))*.01**2
            b = np.column_stack((np.full(n+3, .05), .12*(waves-600)/300))
            lam, v = np.linalg.eigh(cov)
            white = v.T/np.sqrt(lam)[:, None]
            for shift in (.25, .5):
                r = compare(predictions=p, covariance=cov, coefficients=b, training=n,
                            shift=shift, radius=1., tolerance=1e-7)
                error = 0.
                for pair in r["training_pairs"]:
                    i, j = pair["pair"]
                    fit = lsq_linear(white[:, :n]@b[:n], white[:, :n]@(ref[j, :n]-ref[i, :n]),
                                     bounds=(-2, 2), method="bvls")
                    assert fit.success
                    error = max(error, abs(np.linalg.norm(fit.fun)-pair["distance"]))
                first = ref[0]+b@r["first_factor"]
                first[n:] += b[n:]@r["drift_vector"]
                other = ref[0]-b@r["first_factor"]
                for x in (first, other):
                    error = max(error, abs(2*np.linalg.norm(white@(x-r["midpoint"]))-r["drift_upper"]))
                # Unconstrained directional scan by independent QR projection.
                q = np.linalg.qr(white@b)[0]
                h = white[:, n:]@b[n:]
                scan = (h-q@(q.T@h))@np.stack((np.cos(phi), np.sin(phi)))*shift
                gap = float(np.linalg.norm(scan, axis=0).min()-r["drift_lower"])
                assert -1e-7 <= gap <= shift*np.linalg.norm(h, 2)*np.pi/4096+1e-7 and error <= 1e-7
                yield dict(train=train, held=held, shift=shift, error=error, scan_gap=gap, **r)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
