"""Shared passive completions for synthetic coherent drives. #7 8234524049."""
import json
import numpy as np
from os_photonics.passive_ports import solve


def run(include_case=False):
    rng = np.random.Generator(np.random.PCG64(614))
    for n in (3, 5, 8):
        def draw(m):
            return rng.normal(size=(n, m))+1j*rng.normal(size=(n, m))

        def rows(a):
            return np.stack((a.T.real, a.T.imag), axis=-1).tolist()

        for i in range(16):
            s = draw(n)
            s *= .95/np.linalg.norm(s, 2)
            x, q, w = draw(1+i%(n-1)), draw(3), draw(3)

            def records(a):
                return [dict(incident=u, outgoing=v) for u, v in zip(rows(a), rows(s@a))]

            case = dict(task="portfit", phase="exp(-iwt)", wave_unit="sqrt(W/m)", wavelength_nm=1550,
                        channels=list(map(str, range(n))), reference_planes_nm=[0]*n,
                        trials=records(x), holdout=records(q))
            r = solve(request=case, analyzers=rows(w))
            truth = np.vdot(w, s@q).real
            ok = r["status"] == "computed" and r["holdout"] == "consistent"
            if ok:
                low, high = r["bounds"]
                ok = low-1e-10 <= truth <= high+1e-10
                for end, target in zip(r["endpoints"], (low, high)):
                    m = np.array(end["matrix"])@[1, 1j]
                    ok &= (abs(np.trace(w.conj().T@m@q).real-target) <= 1e-10
                           and np.linalg.norm(m@x-s@x) <= 1e-10 and np.linalg.norm(m, 2) <= 1+1e-10)
            entry = dict(n=n, i=i, truth=truth, passed=bool(ok), result=r)
            if include_case:
                entry.update(inputs=np.column_stack((x, q)), matrix=s)
            yield entry


if __name__ == "__main__":
    for row in run():
        print(json.dumps(row, allow_nan=False))
