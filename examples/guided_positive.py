"""Two positive distributions with identical tested surface actions."""
import numpy as np
from os_photonics.guided_positive import positive_trace, positive_moments
from os_photonics.guided_trace import trace_budget
from os_photonics.guided_adjoint import guided_modulation
from guided_bridge import A, B, PUMP, L, build, mapped, DRIVES, combine
from guided_patch import problem, HEAT, FORCE


def study(n):
    data = build(n)[0]
    a, b = mapped(data, A), mapped(data, B)
    powers, forces = mapped(data, PUMP, True)
    front = data["observe"]
    xy = np.asarray(data["structure"]["nodes_m"])[front, :2]
    local = {node: j for j, node in enumerate(front)}
    faces = np.array([[local[v] for v in face] for face in data["triangles"]])
    data.update(opd_weights=(b-a).tolist(), source="positive surface controls")
    rows = guided_modulation(**data, frequencies_Hz=DRIVES)["rows"]
    np.testing.assert_allclose(forces[:, 2], powers*(FORCE/HEAT), atol=1e-22, rtol=1e-12)

    def moments(load, fraction):
        r = positive_trace(size_m=[L, L], xy_m=xy, triangles=faces, nodal=load, fraction=fraction)
        selected = faces[r["face_indices"]]
        cells, total = r["cells_m"], r["total"]
        centers = cells.mean(axis=1)
        ref = xy[selected]
        uv = np.linalg.solve((ref[:, 1:]-ref[:, :1]).transpose(0, 2, 1),
                             (centers-ref[:, 0])[:, :, None])[:, :, 0]
        bary = np.column_stack((1-uv.sum(axis=1), uv))
        tested = np.bincount(selected.ravel(), weights=(bary*total[:, None]).ravel(), minlength=len(xy))
        np.testing.assert_allclose(tested, load, atol=1e-14, rtol=0.)
        np.testing.assert_allclose(total @ centers, load @ xy, atol=1e-17, rtol=0.)
        np.testing.assert_allclose(total.sum(), load.sum(), atol=1e-14, rtol=0.)
        return positive_moments(size_m=[L, L], cells_m=cells, total=total, orders=[144, 144])

    mapped_paths, masks = [], []
    for fraction in (1., .5):
        pump = moments(powers, fraction)
        contrast = moments(b, fraction)-moments(a, fraction)
        fields = np.stack((pump, pump*(FORCE/HEAT), contrast), axis=-1)
        resolved, passed, values = [], [], []
        for row in rows:
            hz = row["frequency_Hz"]
            args = problem(hz, 0, B)
            args.pop("orders")
            args["positive_m"] = args.pop("probe_m")
            args["negative_m"] = problem(hz, 0, A)["probe_m"]
            args["discrete_m"] = combine(row, powers, forces)[:2]
            low, high = [trace_budget(**args, moments=fields[:k, :k]) for k in (97, 145)]
            change = abs(np.array(list(low.values()))-np.array(list(high.values())))
            ok = (change <= .001*abs(high["reference"])+1e-22).all(axis=0)
            errors = np.array(list(high.values())[1:])
            print(n, fraction, hz, high, "change", change.max(axis=0))
            resolved.append(ok)
            passed.append(ok & (abs(errors) <= .05*abs(high["reference"])+1e-22))
            values.append(high["residual"])
        mapped_paths.append(values)
        masks.append(resolved)
        print("counts", n, fraction, np.sum(resolved, axis=0), np.sum(passed, axis=0), flush=True)
    active = np.all(masks, axis=0)
    spread = abs(np.diff(mapped_paths, axis=0))[0]
    print("retained", active.sum(axis=0), "maximum resolved spread",
          np.nanmax(np.where(active, spread, np.nan), axis=0))


if __name__ == "__main__":
    for size in (4, 8, 12):
        study(size)
