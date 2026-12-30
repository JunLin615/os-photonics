"""Common lab-frame Stokes constraints across a partially monitored high-NA pupil."""
from copy import copy, deepcopy
from fractions import Fraction as F
import json
import math
import sys

from .pupil_film import _prepare, _angles, _envelopes
from .pupil_weighted import Monitor as _Monitor, _outward
from .sector_pupil import _interval, _number


def _clip(poly, x, y, bound):
    distances = [x*p+y*r-bound for p, r in poly]
    result = []
    for j, (p, r) in enumerate(poly):
        left, right = distances[j-1], distances[j]
        if left*right < 0:
            h, k = poly[j-1]
            result.append(((right*h-left*p)/(right-left), (right*k-left*r)/(right-left)))
        if right <= 0:
            result.append((p, r))
    return result


def _vertices(q, u, degree, steps):
    """Rational circumscribed polygon clipped to the calibration box."""
    a, b = _interval(q)
    c, d = _interval(u)
    radius = _number(degree)
    if min(a, c) < -1 or max(b, d) > 1 or not 0 <= radius <= 1:
        raise ValueError("expected normalized Q, U and maximum degree")
    if type(steps) is not int or steps < 1:
        raise ValueError("positive tangent count per quadrant required")
    if max(0, a, -b)**2+max(0, c, -d)**2 > radius**2:
        return []
    poly = [(a, c), (b, c), (b, d), (a, d)]
    for i in range(steps):
        t = F(i, steps)
        x, y = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        for _ in range(4):
            poly = _clip(poly, x, y, radius)
            x, y = -y, x
    return list(dict.fromkeys(poly))


def _p_fraction(rect, q, u):
    """Extrema of (1+Q cos(2 phi)+U sin(2 phi))/2 across a rectangle."""
    a, b, c, d = map(float, rect)
    norm = math.hypot(q, u)
    if a <= 0 <= b and c <= 0 <= d:
        lo, hi = -norm, norm
    else:
        center = math.atan2(c+d, a+b)
        angles = [center+math.remainder(math.atan2(y, x)-center, math.tau)
                  for x in (a, b) for y in (c, d)]
        lo_phi, hi_phi = min(angles), max(angles)
        phase = math.atan2(u, q)/2
        values = [q*math.cos(2*z)+u*math.sin(2*z) for z in (lo_phi, hi_phi)]
        k = math.ceil((lo_phi-phase)*2/math.pi)
        while phase+k*math.pi/2 <= hi_phi:
            values.append(norm if k % 2 == 0 else -norm)
            k += 1
        lo, hi = min(values), max(values)
    # Do not clip to [0,1]. The affine extension beyond the physical
    # disk is essential for the outer polygon argument.
    return F(str((1+lo)/2-1e-12)), F(str((1+hi)/2+1e-12))


def _gaussian(center, fwhm, panels, cutoff):
    """Lower weights of complete standard-normal bins on positive wavelengths."""
    l, h = map(float, _interval(center))
    a, b = map(float, _interval(fwhm))
    k = float(_number(cutoff))
    if l <= 0 or a < 0 or k <= 0 or type(panels) is not int or panels <= 0:
        raise ValueError("positive center, cutoff and panels and nonnegative linewidth required")
    if b == 0:
        yield l, h, F(1)
        return
    conversion = 1/math.sqrt(8*math.log(2))
    for i in range(panels):
        x, y = (k*(2*j-panels)/panels for j in (i, i+1))
        # Extremal wavelengths come from different width endpoints
        # on opposite sides of line center.
        lo = math.nextafter(l+x*(b if x < 0 else a)*conversion, -math.inf)
        hi = math.nextafter(h+y*(b if y > 0 else a)*conversion, math.inf)
        if not 0 < lo <= hi or not math.isfinite(hi):
            raise ValueError("require a finite positive spectral core")
        mass = (math.erf(y/math.sqrt(2))-math.erf(x/math.sqrt(2)))/2
        if mass > 1e-15:
            yield lo, hi, F(str(mass-1e-15))


class SharedMonitor(_Monitor):
    """Shortest-rotation transport from +z and scalar obscuration."""

    def _optics(self, stack, target, target_nm, tiles, angle_panels):
        if any("polarization" in row for row in target):
            raise ValueError("omit local polarization for a shared source")
        self._stack = deepcopy(stack)
        pair = []
        for pol in ("s", "p"):
            rows = [dict(row, polarization=pol) for row in target]
            cells, watts, bounds, _ = _prepare(stack, rows, target_nm, tiles, angle_panels)
            pair.append(bounds)
        self._film = list(zip(watts, *pair[0], *pair[1]))
        self._watts = watts
        self._analysis_cells = cells
        self._parts = 1
        # Choose patterns once without any knowledge of source state.
        unpolarized = [[(s+p)/2 for s, p in zip(a, b)] for a, b in zip(*pair)]
        return cells, watts, unpolarized

    def transfer(self, *, source, center_nm, fwhm_nm, scale_range=(1, 1),
                 spectral_panels=8, cutoff_sigma=4, transfer_method="disk", subtiles=(1,1)):
        """Reuse the same monitor commands across a Gaussian wavelength distribution."""
        if not isinstance(source, str) or not source.strip():
            raise ValueError("declare the line shape and coating assumptions")
        if _interval(scale_range)[0] <= 0:
            raise ValueError("positive coating scale range required")
        bins = list(_gaussian(center_nm, fwhm_nm, spectral_panels, cutoff_sigma))
        leftover = 1-sum(w for _, _, w in bins)
        if not bins or not 0 <= leftover < 1:
            raise ValueError("unresolved Gaussian weights")
        cells, angles, keys = self._geometry(subtiles)
        table = {key: [F(0), leftover] for key in keys}
        paired_cache = {}
        for lo, hi, mass in bins:
            if transfer_method == "paired":
                from .pupil_matrix import paired
                left,right = map(float,center_nm)
                spread = max(0.,left-lo,hi-right)
                if spread not in paired_cache:
                    paired_cache[spread] = [
                        paired(stack=self._stack, polarization=pol, angle_deg=[a,b],
                               center_nm=center_nm, excursion_nm=spread, scale_range=scale_range,
                               panels=self._metadata["angle_panels"]) for pol,a,b in keys]
                intervals = paired_cache[spread]
            elif transfer_method == "matrix":
                from .pupil_matrix import enclose
                intervals = (enclose(stack=self._stack, polarization=pol, angle_deg=[a, b],
                                     wavelength_nm=[lo, hi], scale_range=scale_range,
                                     panels=self._metadata["angle_panels"]) for pol, a, b in keys)
            elif transfer_method == "disk":
                intervals = _envelopes(keys, self._stack, lo+(hi-lo)/2, self._metadata["angle_panels"],
                                       wavelength_range_nm=[lo, hi], scale_range=scale_range)
            else:
                raise ValueError("expected disk, matrix or paired spectral transfer")
            for key, (lower, upper) in zip(keys, intervals):
                table[key][0] += mass*_number(lower)
                table[key][1] += mass*_number(upper)
        metadata = dict(
            source=source, center_nm=tuple(center_nm), fwhm_nm=tuple(fwhm_nm),
            scale_range=tuple(scale_range), cutoff_sigma=cutoff_sigma,
            spectral_panels=spectral_panels, unassigned_fraction=float(leftover),
            core_nm=[bins[0][0], bins[-1][1]])
        if transfer_method != "disk":
            metadata["transfer_method"] = transfer_method
        return self._with_transfer(subtiles, cells, angles, table, metadata)

    def profile(self, *, source, center_nm, profile, scale_range=(1,1),
                offset_scale=(1,1), subtiles=(1,1)):
        """Propagate a piecewise-linear target power density at fixed pilot settings."""
        from .pupil_profile import Profile
        if not isinstance(source,str) or not source.strip():
            raise ValueError("declare transfer assumptions")
        model = Profile(**profile, center_nm=center_nm, offset_scale=offset_scale)
        cells, angles, keys = self._geometry(subtiles)
        table = {key: model.bounds(stack=self._stack, polarization=key[0], angle_deg=key[1:],
                                   scale_range=scale_range, panels=self._metadata["angle_panels"])
                 for key in keys}
        metadata = dict(source=source, center_nm=tuple(center_nm), profile=deepcopy(profile),
                        scale_range=tuple(scale_range), offset_scale=tuple(offset_scale),
                        transfer_method="profile")
        return self._with_transfer(subtiles, cells, angles, table, metadata)

    def _geometry(self, subtiles):
        if (not isinstance(subtiles,(list,tuple)) or len(subtiles) != 2 or
                any(type(n) is not int or n < 1 for n in subtiles)):
            raise ValueError("expected two positive target refinement factors")
        nx,ny = subtiles
        cells = []
        for a,b,c,d in self._cells:
            dx,dy = (b-a)/nx,(d-c)/ny
            cells.extend((a+i*dx,a+(i+1)*dx,c+j*dy,c+(j+1)*dy)
                         for j in range(ny) for i in range(nx))
        angles = [_angles(rect) for rect in cells]
        keys = dict.fromkeys((pol, *pair) for pair in angles for pol in ("s", "p"))
        return cells, angles, keys

    def _with_transfer(self, subtiles, cells, angles, table, metadata):
        nx, ny = subtiles
        # Sum s and p enclosures before projecting the single common
        # source state and optimizing the single shared stop.
        other = deepcopy(self)
        other._parts = nx*ny
        other._analysis_cells = cells
        other._film = [(self._watts[i//other._parts]/other._parts,
                        *table[("s", *pair)], *table[("p", *pair)])
                       for i,pair in enumerate(angles)]
        other._metadata["transfer"] = metadata
        if other._parts > 1:
            other._metadata["transfer"]["subtiles"] = tuple(subtiles)
        return other

    def _responses(self, state):
        q, u = map(float, state)
        limit = _number(self._metadata["limit"])
        low, high = [], []
        for cell, (w, s0, s1, p0, p1) in zip(self._analysis_cells, self._film):
            values = [w*((1-f)*s+f*p-limit) for f in _p_fraction(cell, q, u)
                      for s in (s0, s1) for p in (p0, p1)]
            low.append(min(values))
            high.append(max(values))
        return low, high

    def _estimate(self, envelopes, constraints, rx, ry, *, allocate=False):
        if self._parts == 1:
            return super()._estimate(envelopes, constraints, rx, ry, allocate=allocate)
        # Design tiles retain their physical duty code. Only the power
        # integration and jump bounds use the finer target partition.
        model = copy(self)
        model._cells = self._analysis_cells
        def expand(values):
            return [v/self._parts for v in values for _ in range(self._parts)]
        model._areas = expand(self._areas)
        finer = [(expand(capacities),lo,hi) for capacities,lo,hi in constraints]
        return _Monitor._estimate(model,envelopes,finer,rx,ry,allocate=allocate)

    def known_mask(self, *, Q, U, keep):
        """Independently replay fixed tile means in target coordinates."""
        q, u = _number(Q), _number(U)
        if q*q+u*u > 1:
            raise ValueError("unphysical source polarization")
        means = list(map(_number, keep))
        if len(means) != len(self._cells) or min(means) < 0 or max(means) > 1:
            raise ValueError("require one survival fraction per target tile")
        ranges = self._responses((q, u))
        result = []
        for side,sign in zip(ranges,(-1,1)):
            total = F(0)
            for i,mean in enumerate(means):
                # The known mean is for the original tile. An arbitrary
                # mask may preferentially keep the most extreme subtiles.
                ranked = sorted(side[i*self._parts:(i+1)*self._parts], reverse=sign > 0)
                count = mean*self._parts
                whole = int(count)
                total += sum(ranked[:whole])
                if whole < self._parts:
                    total += (count-whole)*ranked[whole]
            result.append(_outward(total,sign))
        return dict(self._metadata, Q=Q, U=U, residual_W=result)

    def assess(self, *, readings, calibration_source, chromatic_error, weight_error,
               shift_u, shift_v, Q=(-1, 1), U=(-1, 1), degree_max=1, tangents=4, allocate=False,
               projections=()):
        """Enclose the power residual with one normalized source Stokes vector."""
        report, args = self._constraints(readings, calibration_source, chromatic_error,
                                         weight_error, shift_u, shift_v)
        if args is None:
            return report
        vertices = _vertices(Q, U, degree_max, tangents)
        for x, y, lo, hi in projections:
            x, y = _number(x), _number(y)
            lo, hi = _interval([lo, hi])
            if not x and not y:
                raise ValueError("zero Stokes projection")
            vertices = _clip(_clip(vertices, x, y, hi), -x, -y, -lo)
        if projections:
            report["projections"] = projections
        report.update(Q=Q, U=U, degree_max=degree_max, tangents=tangents, vertices=len(vertices))
        if not vertices:
            return dict(report, status="incompatible", reason="source_polarization")
        rows = [self._responses(v) for v in vertices]
        tests = [self._estimate(r, *args, allocate=allocate) for r in rows]
        lo = min(r["residual_W"][0] for r in tests)
        hi = max(r["residual_W"][1] for r in tests)
        # Relax the common state separately at every angular location.
        independent = [[op(values) for values in zip(*(r[i] for r in rows))]
                       for i, op in enumerate((min, max))]
        relaxation = self._estimate(independent, *args, allocate=allocate)
        relaxed = relaxation["residual_W"]
        # Polygon vertices can be unphysical. Restore the passive bound
        # after forming the envelope over the physical source set.
        watts = sum(row[0] for row in self._film)
        limit = _number(self._metadata["limit"])
        relaxed = [max(relaxed[0], _outward(-watts*limit, -1)),
                   min(relaxed[1], _outward(watts*(1-limit), 1))]
        lo, hi = max(lo, relaxed[0]), min(hi, relaxed[1])
        status = "below" if hi < 0 else "above" if lo > 0 else "unresolved"
        if allocate:
            def extra(row, key):
                return row["extra_shift"][key] if row["status"] == status else 0.
            report["extra_shift"] = {key: max(extra(relaxation, key), min(extra(r, key) for r in tests))
                                     for key in ("u", "v", "equal")}
        return dict(report, status=status, residual_W=[lo, hi], independent_W=relaxed)


if __name__ == "__main__":
    request = json.load(sys.stdin)
    monitor = SharedMonitor(**request["design"])
    if "transfer" in request:
        monitor = monitor.transfer(**request["transfer"])
    output = dict(recipe=monitor.recipe())
    if "assessment" in request:
        output["assessment"] = monitor.assess(**request["assessment"])
    print(json.dumps(output, allow_nan=False))
