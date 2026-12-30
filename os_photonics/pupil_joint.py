"""Joint power inversion with visible outside bands and separate blocked pairs."""
from fractions import Fraction as F
import json
import sys

from .analyzer_state import _axis
from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_color import _propagate
from .pupil_counts import prepare
from .pupil_guard import _band_columns, _pairs, _ratio
from .pupil_profile import Profile
from .pupil_spectrometer import _bounds, _cuts, _domain, _masses, _share
from .sector_pupil import _interval, _number


def _main(*, source, kind, offsets_nm, photon_anchor_nm, mixture_axes, frames,
          simultaneous, independent_poisson, fixed_shape, unsaturated, bands, alpha):
    offsets = list(map(_number,offsets_nm))
    anchor = _number(photon_anchor_nm)
    if (not isinstance(source,str) or not source.strip() or kind not in ("synthetic","measured")
            or not 2<=len(offsets)<=4 or any(a>=b for a,b in zip(offsets,offsets[1:]))
            or anchor<=0 or anchor+offsets[0]<=0 or len(mixture_axes)!=2):
        raise ValueError("declare provenance, positive wavelengths and two Stokes axes")
    if (not isinstance(frames,list) or not 2<=len(frames)<=32
            or {r["split"] for r in frames}!={"fit","holdout"}):
        raise ValueError("require 2–32 fit and held pairs")
    if not all(x is True for x in (simultaneous,independent_poisson,fixed_shape,unsaturated)):
        return None
    indices = [i for i in range(len(offsets)) for _ in mixture_axes]
    states = [_axis(axis) for _ in offsets for axis in mixture_axes]
    pairs,counts,seen = [],{},set()
    for row in frames:
        key = row["id"]
        dark = _Dark(row["dark"],1,alpha/len(frames))
        if not isinstance(key,str) or not key.strip() or key in seen or dark.key in seen:
            raise ValueError("require unique main and blocked IDs")
        seen.update((key,dark.key))
        core = {k:v for k,v in row.items() if k not in ("dark","outside_nm")}
        low,high,g,h,limits = _bounds(core,offsets,None,anchor,states,indices,dark)
        counts[key] = dark.describe()
        # Effective response after any analyzer but before flat detector gain.
        # Independent boxes are a relaxation of wavelength-dependent calibration.
        outside = row["outside_nm"]
        if set(outside)!=set(bands[1:]):
            raise ValueError("one calibrated response per outside band required")
        for band in bands[1:]:
            left,right = outside[band]
            a,b = _interval(left)
            c,d = _interval(right)
            if min(a,c)<0 or a+c<=0:
                raise ValueError("nonnegative responses with a positive total floor required")
            low[0].append(a)
            low[1].append(d)
            high[0].append(b)
            high[1].append(c)
        pairs.append((key,row["split"],low,high,g,h,limits))
    return pairs,counts,len(indices)


def compare(*, spectrometer, guard, main_risk, guard_risk, same_distribution):
    """Fit component and band powers, then test all held rows together."""
    risk = _number(main_risk)+_number(guard_risk)
    if min(main_risk,guard_risk)<1e-12 or risk>=1:
        raise ValueError("allocate both family risks")
    if same_distribution is not True:
        return dict(status="unresolved",reason="unconfirmed common spectrum")
    monitor,rows = _pairs(**guard,alpha=guard_risk)
    if rows is None:
        return dict(status="unresolved",guard=monitor)
    bands = monitor["bands"]
    main = _main(**spectrometer,bands=bands,alpha=main_risk)
    if main is None:
        return dict(status="unresolved",reason="main count assumptions")
    pairs,counts,n = main
    report = dict(source=spectrometer["source"],kind=spectrometer["kind"],main_risk=main_risk,
                  counts=counts,guard=monitor,bands=bands,offsets_nm=spectrometer["offsets_nm"],
                  mixture_axes=spectrometer["mixture_axes"],photon_anchor_nm=spectrometer["photon_anchor_nm"])
    size = n+len(bands)-1
    fit,held = _domain(size),[]
    def expand(curves):
        return tuple([row[0]]*n+list(row[1:]) for row in curves)

    for key,split,low,high,limits in rows:
        lo,hi = expand(low),expand(high)
        cuts,_ = _cuts(lo,hi,F(1),F(1),limits)
        if split=="fit":
            fit.extend(cuts)
        else:
            held.append((key,lo,hi,cuts,"ratio"))
    for key,split,lo,hi,g,h,limits in pairs:
        cuts,_ = _cuts(lo,hi,g,h,limits)
        if split=="fit":
            fit.extend(cuts)
        else:
            held.append((key,lo,hi,cuts,"share"))
    vertices = _masses(fit,size)
    if not vertices:
        return dict(report,status="fit_mismatch")
    predictions = []
    joint = fit.copy()
    for key,lo,hi,cuts,quantity in held:
        evaluate = _ratio if quantity=="ratio" else _share
        values = [evaluate(side,p) for p in vertices for side in (lo,hi)]
        predictions.append({"id":key,quantity:_span(values)})
        joint.extend(cuts)
    witnesses = _masses(joint,size)
    powers = [(sum(p[:n]),*p[n:]) for p in vertices]
    return dict(report,status="not_excluded" if witnesses else "holdout_mismatch",
                holdout=predictions,band_fractions=[_span(v) for v in zip(*powers)],
                joint_weights=list(map(str,witnesses[0])) if witnesses else None,
                fit_vertices=[list(map(str,v)) for v in vertices])


def solve(*, spectrometer, guard, alpha, guard_risk, same_distribution, bands_nm,
          design, assessment, observation, common_geometry, band_panels=1,
          center_nm=None, scale_range=(1,1), subtiles=(1,1), segments=1):
    """Use the same incident powers for both count families and one pupil mask."""
    remaining = _number(alpha)-_number(guard_risk)
    if remaining<_number(2e-12) or _number(alpha)>=1:
        raise ValueError("reserve risk for spectrometer and pilot")
    if common_geometry is not True:
        return dict(status="unresolved",reason="unconfirmed common geometry")
    risk = _span([remaining/2])[0]
    audit = compare(spectrometer=spectrometer,guard=guard,main_risk=risk,
                    guard_risk=guard_risk,same_distribution=same_distribution)
    report = dict(spectrum=audit,alpha=alpha,bands_nm=bands_nm,band_panels=band_panels)
    if "fit_vertices" not in audit:
        return dict(report,status=audit["status"])
    pilot = prepare(**observation,alpha=risk)
    report["pilot"] = pilot
    if pilot["status"]!="prepared":
        return dict(report,status=pilot["status"])
    if center_nm is None:
        center_nm = [audit["photon_anchor_nm"]]*2
    low,high = _interval(center_nm)
    offsets = audit["offsets_nm"]
    core = (low+_number(offsets[0]),high+_number(offsets[-1]))
    columns = _band_columns(audit,bands_nm,band_panels,core)
    model = Profile(source=audit["source"],kind=audit["kind"],center_nm=center_nm,
                    knots=[[x,0,1] for x in offsets],segments=segments,missing_fraction=0)
    states = [(i,axis) for i in range(len(offsets)) for axis in audit["mixture_axes"]]
    vertices = [tuple(map(F,v)) for v in audit["fit_vertices"]]
    return _propagate(report,model,states,vertices,design,assessment,subtiles,
                      scale_range,center_nm,segments,outside_columns=columns)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
