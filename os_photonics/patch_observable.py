"""Linear readout of omitted heat flux and traction on independent meshes."""
from collections import defaultdict
from fractions import Fraction

from .film_loads import _finite, _vector
from .patch_loads import _mixed, _orient, _pairs, _shapes, _surface, _upper


def _fan(poly):
    for i in range(2, len(poly)):
        tri = (poly[0], poly[i-1], poly[i])
        yield tri, _orient(*tri)/2


def _matrix(src, sensor, mask):
    # Each product belongs to the original source and sensitivity
    # triangles, even after clipping against the independent mask.
    total, kept = defaultdict(int), defaultdict(int)
    for i, j, polygon in _pairs(src, sensor):
        for tri, area in _fan(polygon):
            for m, n, w in _mixed(tri, area, src[i], sensor[j]):
                total[m, n] += w
            box = [(min(c), max(c)) for c in zip(*tri)]
            for _, _, clipped in _pairs([(tri, box, None)], mask):
                for sub, weight in _fan(clipped):
                    for m, n, v in _mixed(sub, weight, src[i], sensor[j]):
                        kept[m, n] += v
    lost = {key: value-kept[key] for key, value in total.items()}
    if any(v < 0 for v in lost.values()):
        raise ValueError("inconsistent clipped sensitivity coverage")
    return total, kept, lost


def _areas(src, mask):
    # Integrated source basis functions, independent of sensor coverage.
    total, kept = defaultdict(int), defaultdict(int)
    for tri, _, ids in src:
        for i in ids:
            total[i] += _orient(*tri)/6
    for i, _, poly in _pairs(src, mask):
        xy, _, ids = src[i]
        for tri, area in _fan(poly):
            for p in tri:
                for m, shape in zip(ids, _shapes(xy, p)):
                    kept[m] += area*shape/3
    return total, kept, {i: value-kept[i] for i, value in total.items()}


def _readout(matrix, areas, loads, coefficients, errors):
    # A mask can cover a region where the sensitivity is unknown.
    # Keep each requested domain's coverage decision separate.
    area = sum(areas.values())
    unknown = area-sum(matrix.values())
    if unknown < 0:
        raise ValueError("excess readout coverage")
    integrated = [float(sum(w*loads[m][d] for m, w in areas.items())) for d in range(4)]
    result = dict(area_m2=float(area), missing_sensitivity_m2=float(unknown),
                  power_W=integrated[0], force_N=integrated[1:])
    if unknown:
        return dict(result, status="unresolved", value=None), None
    components = [0]*4
    bound = 0
    nodal = defaultdict(int)
    for (m, n), weight in matrix.items():
        for d in range(4):
            load = weight*loads[m][d]
            contribution = load*coefficients[n][d]
            components[d] += contribution
            bound += abs(contribution)
            nodal[n, d] += load
    value = sum(components)
    result.update(status="computed", heat=float(components[0]), force_xyz=list(map(float, components[1:])),
                  value=float(value), absolute_contribution_bound=_upper(bound))
    radius = 0
    if errors is not None:
        # A coefficient is shared over all incident elements at its node.
        radius = sum(abs(v)*errors[n][d] for (n, d), v in nodal.items())
        result.update(coefficient_radius=_upper(radius),
                      interval=[-_upper(radius-value), _upper(value+radius)])
    return result, (value-radius, value+radius)


def patch_observable(*, source, footprint, retained, flux_W_m2, traction_Pa, sensitivity):
    """Integrate a scalar load response on the full, retained and omitted regions."""
    return _responses(source=source, footprint=footprint, retained=retained,
                      flux_W_m2=flux_W_m2, traction_Pa=traction_Pa,
                      sensitivity=sensitivity, include_sum=False)[0]


def _responses(*, source, footprint, retained, flux_W_m2, traction_Pa, sensitivity, include_sum):
    src, z = _surface(footprint, "footprint")
    mask, zm = _surface(retained, "retained")
    sensor, zs = _surface(sensitivity, "sensitivity")
    if z != zm or z != zs:
        raise ValueError("all surfaces must share one registered plane")
    if not all(isinstance(v, str) and v.strip() for v in (source, sensitivity["source"], sensitivity["unit"])):
        raise ValueError("identify the loads, sensitivity and output unit")

    loads, coeff, errors = _inputs(footprint, flux_W_m2, traction_Pa, sensitivity)
    areas = _areas(src, mask)
    matrices = _matrix(src, sensor, mask)
    names = ("full", "retained", "omitted")
    domains, bounds = {}, {}
    for key, matrix, size in zip(names, matrices, areas):
        domains[key], bounds[key] = _readout(matrix, size, loads, coeff, errors)
    if include_sum and bounds["full"] is not None:
        # Add incident loads before taking absolute values in the box norm.
        def combine(full, kept, _):
            return {key: value+kept.get(key, 0) for key, value in full.items()}
        _, bounds["sum"] = _readout(combine(*matrices), combine(*areas), loads, coeff, errors)
    return dict(source=source, sensitivity_source=sensitivity["source"],
                unit=sensitivity["unit"], **domains), bounds


def _inputs(footprint, flux_W_m2, traction_Pa, sensitivity):
    def rows(count, heat, forces, nonnegative=False):
        if (len(heat) != count or len(forces) != count or not all(map(_finite, heat))
                or any(not _vector(v, 3) for v in forces)):
            raise ValueError("expected scalar and xyz fields in node order")
        result = [list(map(Fraction, [q, *f])) for q, f in zip(heat, forces)]
        if nonnegative and any(min(row) < 0 for row in result):
            raise ValueError("expected nonnegative absolute error limits")
        return result

    loads = rows(len(footprint["nodes_m"]), flux_W_m2, traction_Pa)
    if any(v[0] < 0 for v in loads):
        raise ValueError("expected nonnegative heat flux")
    count = len(sensitivity["nodes_m"])
    coeff = rows(count, sensitivity["heat_per_W"], sensitivity["force_per_N"])
    errors = sensitivity.get("absolute_error")
    if errors is not None:
        errors = rows(count, errors["heat_per_W"], errors["force_per_N"], True)
    return loads, coeff, errors
