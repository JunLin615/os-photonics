"""Joint power inversion with visible outside bands and separate blocked pairs."""
from fractions import Fraction as F
import json
import sys

from .analyzer_axis import compare as _align
from .analyzer_state import _axis
from .pupil_response import _absolute, _shares
from .analyzer_swap import _Dark
from .pupil_budget import _span
from .pupil_color import _propagate
from .pupil_counts import prepare
from .pupil_drift import envelope
from .pupil_moments import cuts as _moments
from .pupil_guard import _band_columns, _pairs, _ratio
from .pupil_profile import Profile
from .pupil_spectrometer import _bounds, _cuts, _domain, _masses, _share
from .sector_pupil import _interval, _number


def _main(*, source, kind, offsets_nm, photon_anchor_nm=None, source_interval_nm=None, mixture_axes, frames,
          simultaneous, independent_poisson, fixed_shape, unsaturated, bands, alpha, share_bounds):
    offsets = list(map(_number,offsets_nm))
    if (source_interval_nm is None)==(photon_anchor_nm is None):
        raise ValueError("give a fixed photon anchor or a shared source interval")
    anchor = _number(photon_anchor_nm) if source_interval_nm is None else _interval(source_interval_nm)[0]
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
        if source_interval_nm is None:
            low,high,g,h,limits = _bounds(core,offsets,None,anchor,states,indices,dark,share_bounds)
        else:
            low,high,g,h,limits = _absolute(core,offsets,source_interval_nm,states,dark,share_bounds)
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


def _compare(*, spectrometer, guard, main_risk, guard_risk, same_distribution,gain,moments,
            alignment=None, visibility=None, calibration_grid=(1,1)):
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
    if (len(calibration_grid)!=2 or any(type(n) is not int or n<1 for n in calibration_grid)
            or alignment is None and tuple(calibration_grid)!=(1,1)):
        raise ValueError("require positive roll and visibility subdivisions with alignment")
    bounds = calibration = None
    if (alignment is None)!=(visibility is None):
        raise ValueError("provide both alignment and visibility")
    if alignment is not None:
        low,high = _interval(visibility)
        if low<0 or high>1:
            raise ValueError("science visibility outside [0,1]")
        calibration = _align(**alignment)
        if "absolute_deg" not in calibration:
            return dict(status=calibration["status"],alignment=calibration)
        bounds = _shares(calibration["absolute_deg"],(low,high),F("1e-11"))
    main = _main(**spectrometer,bands=bands,alpha=main_risk,share_bounds=bounds)
    if main is None:
        return dict(status="unresolved",reason="main count assumptions")
    pairs,counts,n = main
    report = dict(source=spectrometer["source"],kind=spectrometer["kind"],main_risk=main_risk,
                  counts=counts,guard=monitor,bands=bands,offsets_nm=spectrometer["offsets_nm"],
                  mixture_axes=spectrometer["mixture_axes"])
    interval = spectrometer.get("source_interval_nm")
    if interval is not None:
        report["source_interval_nm"] = interval
    else:
        report["photon_anchor_nm"] = spectrometer["photon_anchor_nm"]
    if calibration is not None:
        report.update(alignment=calibration,visibility=visibility)
    size = n+len(bands)-1
    fit,held = _domain(size),[]
    def expand(curves):
        return tuple([row[0]]*n+list(row[1:]) for row in curves)

    for key,split,minimum,maximum,limits in rows:
        lo,hi = expand(minimum),expand(maximum)
        cuts,_ = _cuts(lo,hi,*gain("guard",key),limits)
        if split=="fit":
            fit.extend(cuts)
        else:
            held.append((key,lo,hi,cuts,"ratio"))
    prior = _moments(spectrometer,len(bands)-1,moments)
    if moments is not None:
        report["moments"] = moments
    guard_cuts = fit+[plane for row in held for plane in row[3]]
    def partitions():
        if tuple(calibration_grid)==(1,1):
            yield pairs
            return
        nr,nv = calibration_grid
        for a,b in calibration["absolute_deg"]:
            angles = [a]+[a+(b-a)*i/nr for i in range(1,nr)]+[b]
            for x,y in zip(angles,angles[1:]):
                for j in range(nv):
                    limits = [low+(high-low)*i/nv for i in (j,j+1)]
                    box = _shares([[x,y]],limits,F("1e-11"))
                    yield _main(**spectrometer,bands=bands,alpha=main_risk,share_bounds=box)[0]

    vertices = set()
    joint_families = []
    predictions = []
    counts_per_box = []
    for group in partitions():
        constraints = fit.copy()
        omitted = held.copy()
        for key,split,lo,hi,g,h,limits in group:
            u,v = gain("main",key)
            cuts,_ = _cuts(lo,hi,g*u,h*v,limits)
            if split=="fit":
                constraints.extend(cuts)
            else:
                omitted.append((key,lo,hi,cuts,"share"))
        constraints.extend(prior)
        points = _masses(constraints,size)
        counts_per_box.append(len(points))
        if not points:
            continue
        vertices.update(points)
        for i,(key,lo,hi,cuts,quantity) in enumerate(omitted):
            evaluate = _ratio if quantity=="ratio" else _share
            values = [evaluate(side,p) for p in points for side in (lo,hi)]
            limits = _span(values)
            if i==len(predictions):
                predictions.append({"id":key,quantity:limits})
            else:
                total = predictions[i][quantity]
                total[:] = [min(total[0],limits[0]),max(total[1],limits[1])]
            constraints.extend(cuts)
        joint_families.append(constraints)
    if calibration is not None:
        report.update(calibration_grid=list(calibration_grid),vertices_per_box=counts_per_box)
    if not vertices:
        return dict(report,status="fit_mismatch")
    vertices = sorted(vertices)
    if calibration is None and interval is None:
        witnesses = _masses(joint_families[0],size)
        status = "not_excluded" if witnesses else "holdout_mismatch"
    elif calibration is not None and calibration["status"]!="not_excluded":
        witnesses,status = [],calibration["status"]
    else:
        # Do not use joint angles to narrow predictions. Test one fixed
        # angle and visibility for every analyzer, including held rows.
        fixed = None
        if calibration is not None:
            arc = calibration["joint_relative_deg"][0]
            anchor = calibration["reference_roll_deg"] or [-90,90]
            roll = (sum(arc)+sum(anchor))/2
            contrast = (low+high)/2
            fixed = _shares([[roll,roll]],(contrast,),F(0))
            report.update(trial_roll_deg=roll,trial_visibility=float(contrast))
        trial = spectrometer.copy()
        if interval is not None:
            midpoint = float(sum(_interval(interval))/2)
            trial["source_interval_nm"] = [midpoint,midpoint]
            report["trial_center_nm"] = midpoint
        check = _main(**trial,bands=bands,alpha=main_risk,share_bounds=fixed)
        for key,_,lo,hi,g,h,limits in check[0]:
            u,v = gain("main",key)
            guard_cuts.extend(_cuts(lo,hi,g*u,h*v,limits)[0])
        witnesses = _masses(guard_cuts+prior,size)
        status = "not_excluded"
        if not witnesses:
            compatible = any(_masses(family,size) for family in joint_families)
            status = "unresolved" if compatible else "holdout_mismatch"
            report["reason"] = "no shared witness at trial calibration"
    powers = [(sum(p[:n]),*p[n:]) for p in vertices]
    return dict(report,status=status,
                holdout=predictions,band_fractions=[_span(v) for v in zip(*powers)],
                joint_weights=list(map(str,witnesses[0])) if witnesses else None,
                fit_vertices=[list(map(str,v)) for v in vertices])


def compare(*, spectrometer, guard, main_risk, guard_risk, same_distribution,
            alignment=None, visibility=None, calibration_grid=(1,1),drift=None,moments=None):
    """Return pre-gain predictions with an optional common response drift."""
    args = dict(spectrometer=spectrometer,guard=guard,main_risk=main_risk,guard_risk=guard_risk,
                same_distribution=same_distribution,alignment=alignment,visibility=visibility,
                calibration_grid=calibration_grid,moments=moments)
    if drift is None:
        return _compare(**args,gain=lambda name,key:(F(1),F(1)))
    return envelope(_compare,drift,**args)


def solve(*, spectrometer, guard, alpha, guard_risk, same_distribution, bands_nm,
          design, assessment, observation, common_geometry, band_panels=1,
          center_nm=None, scale_range=(1,1), subtiles=(1,1), segments=1,
          alignment=None, visibility=None, calibration_grid=(1,1),drift=None,moments=None):
    """Use the same incident powers for both count families and one pupil mask."""
    remaining = _number(alpha)-_number(guard_risk)
    if remaining<_number(2e-12) or _number(alpha)>=1:
        raise ValueError("reserve risk for spectrometer and pilot")
    if common_geometry is not True:
        return dict(status="unresolved",reason="unconfirmed common geometry")
    risk = _span([remaining/2])[0]
    audit = compare(spectrometer=spectrometer,guard=guard,main_risk=risk,
                    guard_risk=guard_risk,same_distribution=same_distribution,
                    alignment=alignment,visibility=visibility,calibration_grid=calibration_grid,drift=drift,moments=moments)
    report = dict(spectrum=audit,alpha=alpha,bands_nm=bands_nm,band_panels=band_panels)
    if "fit_vertices" not in audit:
        return dict(report,status=audit["status"])
    pilot = prepare(**observation,alpha=risk)
    report["pilot"] = pilot
    if pilot["status"]!="prepared":
        return dict(report,status=pilot["status"])
    if "source_interval_nm" in audit:
        if center_nm is not None:
            raise ValueError("shared source interval already fixes the optical support")
        center_nm = audit["source_interval_nm"]
    elif center_nm is None:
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
