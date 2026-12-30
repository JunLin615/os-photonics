"""Spatial measurement of the 121 ambiguity. #7 registration 8230858384."""
import json
import numpy as np
from heat_twins import twins, L, P, MODES
from os_photonics.thermal_receiver import response
from os_photonics.thermal_modes import project
from os_photonics.thermal_slab import observe


def discrete(n, sources, receivers):
    """Independent Cartesian finite-volume basis at aligned cell centers."""
    nodes = (np.arange(n)+.5)/n
    angle = np.pi*np.arange(n)
    axial = angle+np.pi/2
    xy = np.sqrt(2.)*np.cos(np.outer(nodes, angle))
    xy[:, 0] = 1.
    z = np.sqrt(2.)*np.sin(np.outer(nodes, axial))
    eigen = (2*n*np.sin(angle/(2*n)))**2
    vertical = (2*n*np.sin(axial/(2*n)))**2
    inverse = 1/(vertical[:, None, None]+eigen[:, None]+eigen)

    def means(boxes):
        grid = n*boxes/L
        np.testing.assert_allclose(grid, np.rint(grid), atol=1e-12, rtol=0)
        return np.array([[basis[i:j].mean(axis=0) for basis, (i, j) in zip((xy, xy, z), box)]
                         for box in np.rint(grid).astype(int)])

    fs, fr = means(sources), means(receivers)
    rows = []
    for u in fr:
        x, y, depth = np.moveaxis(fs*u, 1, 0)
        green = (depth@inverse.reshape(n, -1)).reshape(-1, n, n)
        rows.append(np.einsum("ij,ijk,ik->i", x, green, y)/L)
    return np.array(rows)


def run():
    model = twins()
    points = np.array(model["points_m"])
    width = model["width_m"]
    sources = L/2+points[..., None]+np.array([-.5, .5])*width
    receivers = L*np.array([[x, y, z] for y in ((.375, .625), (0., 1.))
                            for z in ((0., .25), (.75, 1.)) for x in ((0., .5), (.5, 1.))])
    args = dict(length_m=L, conductivity_W_mK=1., sources_m=sources, receivers_m=receivers)
    coarse, fine = [response(**args, order=n) for n in (32, 64)]
    matrix = fine["response_K_W"]
    methods = dict(continuum=matrix, coarse=coarse["response_K_W"],
                   fv64=discrete(64, sources, receivers), fv128=discrete(128, sources, receivers))
    x, y, z = points.T
    pattern = np.sign(x)*np.where(abs(y) < L/10, 1., -1.)
    changes = np.column_stack([pattern*(z < 0), pattern*(z > 0)])*P/32
    base = np.array(model["rows"][0]["shares_32"])*P/32
    modes = project(points_m=points, power_W=base, origin_m=[-L/2]*3, lengths_m=[L]*3,
                    conductivity_W_mK=1., modes=MODES, widths_m=[width]*3)
    col = modes["basis"][:, -2]/(L**3*modes["eigenvalue_m2_inv"][-2])
    difference = np.array([[-1., 1., 0., 0.], [0., 0., -1., 1.]])
    forward = difference@matrix[:4]@changes
    weights = np.linalg.solve(forward.T, changes.T@col)
    read = weights@difference
    # Verify row-space sufficiency without a prior on other source moments.
    constraints = np.vstack([x/L, modes["basis"][:, 1]])
    defect = col-read@matrix[:4]
    multiplier = np.linalg.lstsq(constraints.T, defect, rcond=None)[0]
    residual = P*np.max(abs(defect-multiplier@constraints))
    # Use one fixed linear readout on every input. Entrywise tail error
    # propagates through this readout without assuming independent signs.
    for code in ((0, 0), (0, -1), (0, 1), (-1, 0), (1, 0), (1, -1), (-1, 1)):
        p = base+changes@code
        ref = col@p
        slabs = observe(depth_m=z+L/2, power_W=p, widths_m=width, height_m=L, area_m2=L**2,
                        conductivity_W_mK=1., slabs_m=L*np.array([[.30, .44], [.56, .70]]))
        valid = bool(abs(ref) > 1e-12)
        values = {}
        for method, transfer in methods.items():
            t = transfer@p
            value = read@t[:4]
            values[method] = dict(regions_K=t.tolist(), contrast_K=(difference@t[:4]).tolist(),
                                  blank_K=(difference@t[4:]).tolist(), estimate_K=value,
                                  passed=bool(valid and ref*value > 0 and abs(value-ref) <= .01*abs(ref)))
        tail = abs(read)@fine["tail_K_W"][:4]@p
        gap = abs(values["continuum"]["estimate_K"]-ref)
        budgets = []
        for error in (1e-14, 1e-12, 1e-10, 1e-8):
            radius = abs(read).sum()*error+tail+gap
            budgets.append(dict(per_region_K=error, radius_K=radius,
                                same=bool(valid and radius < abs(ref)),
                                passed=bool(valid and radius <= .01*abs(ref))))
        yield dict(code=code, power_W=p.tolist(), reference_K=ref, valid=valid,
                   slab_K=slabs["rise_K"][0]-slabs["rise_K"][1], weights=weights.tolist(),
                   transfer_K=forward.tolist(), condition=np.linalg.cond(forward),
                   row_residual_K=residual, tail_K=tail, coarse_tail_K=abs(read)@coarse["tail_K_W"][:4]@p,
                   values=values, budgets=budgets)


if __name__ == "__main__":
    for result in run():
        print(json.dumps(result, allow_nan=False))
