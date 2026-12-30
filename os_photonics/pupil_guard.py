"""Constrain power missed by a spectrometer with separate, calibrated guard pairs."""
from fractions import Fraction as F
import json
import sys

from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_color import _solve as _color
from .pupil_matrix import paired
from .pupil_spectrometer import _cuts, _domain, _masses
from .sector_pupil import _interval, _number


def _response(values, n, reference):
    if len(values)!=n:
        raise ValueError("one response interval per band required")
    pairs = [_interval(pair) for pair in values]
    if any(lo<0 or reference and not lo for lo,_ in pairs):
        raise ValueError("require nonnegative responses and strictly positive reference floors")
    return tuple(zip(*pairs))


def _ratio(curves, weights):
    t,c = (sum(a*b for a,b in zip(row,weights)) for row in curves)
    return t/c


def _pairs(*, source, kind, bands, frames, alpha, simultaneous, independent_poisson,
            unsaturated, fixed_distribution):
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not 1e-12<=_number(alpha)<1):
        raise ValueError("declare provenance, kind and family risk")
    report = dict(source=source,kind=kind,bands=bands,alpha=alpha)
    if not all(x is True for x in (simultaneous,independent_poisson,unsaturated,fixed_distribution)):
        return dict(report,status="unresolved",reason="guard count or illumination assumptions"), None
    n = len(bands)
    if (not isinstance(bands,list) or not 2<=n<=4 or bands[0]!="core"
            or any(not isinstance(b,str) or not b.strip() for b in bands) or len(set(bands))!=n):
        raise ValueError("provide core followed by 1–3 distinct outside bands")
    if (not isinstance(frames,list) or not 2<=len(frames)<=32
            or {r["split"] for r in frames}!={"fit","holdout"}):
        raise ValueError("require 2–32 fit and held pairs")
    seen = set()
    pairs = []
    raw = {}
    for row in frames:
        if set(row)!={"id","T","C","dark","split","signal","reference"}:
            raise ValueError("expected paired counts, blocked frame and response intervals")
        key = row["id"]
        dark = _Dark(row["dark"],1,alpha/len(frames))
        if not isinstance(key,str) or not key.strip() or key in seen or dark.key in seen:
            raise ValueError("do not reuse frame IDs")
        seen.update((key,dark.key))
        net = dark.add(row)
        raw[key] = dark.describe()
        t0,t1 = _response(row["signal"],n,False)
        c0,c1 = _response(row["reference"],n,True)
        low,high = (t0,c1),(t1,c0)
        # Intersect using the bounded probability T/(T+C) even if
        # the reference mean can vanish. Report T/C for the held rows.
        limits = dark.probability(net) if net else None
        pairs.append((key,row["split"],low,high,limits))
    report["counts"] = raw
    return report,pairs


def compare(*, source, kind, bands, frames, alpha, simultaneous, independent_poisson,
            unsaturated, fixed_distribution):
    """Return fit-only power bounds and held guard-to-reference ratios."""
    report,pairs = _pairs(source=source,kind=kind,bands=bands,frames=frames,alpha=alpha,
                          simultaneous=simultaneous,independent_poisson=independent_poisson,
                          unsaturated=unsaturated,fixed_distribution=fixed_distribution)
    if pairs is None:
        return report
    n = len(bands)
    fit,held = _domain(n),[]
    for key,split,low,high,limits in pairs:
        cuts,_ = _cuts(low,high,F(1),F(1),limits)
        if split=="fit":
            fit.extend(cuts)
        else:
            held.append((key,low,high,cuts))
    points = _masses(fit,n)
    if not points:
        return dict(report,status="fit_mismatch")
    joint = fit.copy()
    predictions = []
    for key,a,b,cuts in held:
        values = [_ratio(side,p) for p in points for side in (a,b)]
        predictions.append(dict(id=key,ratio=_span(values),not_excluded=bool(_masses(fit+cuts,n))))
        joint.extend(cuts)
    witnesses = _masses(joint,n)
    return dict(report,status="not_excluded" if witnesses else "holdout_mismatch",
                joint_weights=list(map(float,witnesses[0])) if witnesses else None,
                fit_vertices=[[str(v) for v in point] for point in points],
                outside_fraction=_span([1-p[0] for p in points]),
                band_fractions=[_span([p[i] for p in points]) for i in range(n)],
                holdout=predictions)


def _band_columns(result, bands_nm, panels, core, partitions=None):
    if type(panels) is not int or panels<1 or set(bands_nm)!=set(result["bands"][1:]):
        raise ValueError("supply one wavelength interval per outside band and positive panel count")
    windows = [_interval(bands_nm[key]) for key in result["bands"][1:]]
    ordered = sorted([core,*windows])
    if ordered[0][0]<=0 or any(b>=c for (_,b),(c,_) in zip(ordered,ordered[1:])):
        raise ValueError("require positive disjoint spectral supports")

    def prepare(optics, angles, scale):
        limit = _number(optics._metadata["limit"])
        def band(low,high,pieces):
            edges = [low+(high-low)*i/panels for i in range(panels+1)]
            table = {}
            for angle in dict.fromkeys(angles):
                def bounds(intervals):
                    values = [paired(stack=optics._stack,polarization=pol,angle_deg=angle,
                                     center_nm=_span([a,b]),excursion_nm=0,scale_range=scale,
                                     panels=optics._metadata["angle_panels"])
                              for pol in ("s","p") for a,b in intervals]
                    return _number(min(a for a,b in values)),_number(max(b for a,b in values))
                if pieces is None:
                    table[angle] = bounds(list(zip(edges,edges[1:])))
                else:
                    # Any polarization may occur at each wavelength.
                    # Average the two envelopes using known power masses.
                    terms = [(w,bounds([(a,b)])) for a,b,w in pieces]
                    table[angle] = tuple(sum(w*pair[i] for w,pair in terms) for i in (0,1))
            return [[row[0]*(table[angle][i]-limit) for row,angle in zip(optics._film,angles)]
                    for i in (0,1)]
        return [band(a,b,(partitions or {}).get(key))
                for (a,b),key in zip(windows,result["bands"][1:])]
    return prepare


def _transfer(result, bands_nm, panels, core):
    columns = _band_columns(result,bands_nm,panels,core)
    def prepare(optics, angles, scale):
        bounds = columns(optics,angles,scale)
        terms = []
        for vertex in result["fit_vertices"]:
            fraction,*weights = map(F,vertex)
            outside = [[sum(w*x for w,x in zip(weights,values))
                        for values in zip(*(pair[j] for pair in bounds))] for j in (0,1)]
            terms.append((fraction,outside))

        def mixes(envelopes):
            for fraction,outside in terms:
                yield [[fraction*x+y for x,y in zip(a,b)] for a,b in zip(envelopes,outside)]
        return mixes
    return prepare


def solve(*, guard, spectrometer, alpha, guard_risk, blind_outside, same_distribution,
          bands_nm=None, band_panels=1, **kwargs):
    """Apply the guard upper bound to a spectrometer blind outside the core."""
    if blind_outside is not True or same_distribution is not True:
        return dict(status="unresolved",reason="guard and spectrometer support")
    if ("outside" in spectrometer or spectrometer["complete_support"] is not False
            or "alpha" in guard or not 1e-12<=_number(guard_risk)<_number(alpha)<1):
        raise ValueError("declare incomplete support and allocate guard risk within total risk")
    remainder = _number(alpha)-_number(guard_risk)
    if remainder < _number(2e-12):
        raise ValueError("reserve risk for spectrometer and pilot")
    result = compare(**guard,alpha=guard_risk)
    report = dict(guard=result,alpha=alpha)
    if "outside_fraction" not in result:
        return dict(report,status=result["status"])
    upper = result["outside_fraction"][1]
    if upper>=1:
        status = "unresolved" if result["status"]=="not_excluded" else result["status"]
        return dict(report,status=status,reason="no positive core power floor")
    outside = dict(max_fraction=upper,max_lambda_efficiency_nm=0)
    # Blind pairs have arbitrary brightness. Any nonzero core fraction
    # rescales brightness without changing their mean ratios.
    transfer = None
    if bands_nm is not None:
        center = kwargs.get("center_nm")
        if center is None:
            center = [spectrometer["photon_anchor_nm"]]*2
        low,high = _interval(center)
        offsets = spectrometer["offsets_nm"]
        core = (low+_number(offsets[0]),high+_number(offsets[-1]))
        transfer = _transfer(result,bands_nm,band_panels,core)
        report.update(bands_nm=bands_nm,band_panels=band_panels)
    pupil = _color(**kwargs,guard_transfer=transfer,alpha=_span([remainder])[0],
                   spectrometer=dict(spectrometer,outside=outside))
    status = pupil["status"] if result["status"]=="not_excluded" else result["status"]
    audit = pupil.get("spectrum",{})
    if result["joint_weights"] and audit.get("joint_masses"):
        core,*other = result["joint_weights"]
        report["joint_power_fractions"] = dict(
            core_components=[core*x for x in audit["joint_masses"]],outside_bands=other)
    return dict(report,status=status,pupil=pupil)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
