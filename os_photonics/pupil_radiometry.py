"""Transfer the whole calibrated count fit to an angular pupil and film."""
from copy import deepcopy
import json
import sys

from .pupil_budget import _span
from .pupil_color import _propagate
from .pupil_counts import prepare
from .pupil_guard import _band_columns
from .pupil_profile import Profile
from .pupil_meter_lines import _spectrum
from .pupil_quadratic import QuadraticProfile
from .pupil_standard import _solve
from .sector_pupil import _number


def _partition(nodes,power,n):
    pieces = []
    for i,(a,b) in enumerate(zip(nodes,nodes[1:])):
        left,right = power[i:i+2]
        for k in range(n):
            # Trapezoid area on an affine segment, in incident watts
            # up to a common positive normalization.
            height = left+(right-left)*(2*k+1)/(2*n)
            if height:
                pieces.append((a+(b-a)*k/n,a+(b-a)*(k+1)/n,height*(b-a)/n))
    area = sum(w for _,_,w in pieces)
    return [(a,b,w/area) for a,b,w in pieces]


def solve(*,meter,calibration,design,assessment,observation,pilot_risk,common_geometry,
          panels=1,segments=1,subtiles=(1,1),scale_range=(1,1),core_angle_panels=None,core_order=1,
          outside_segments=None,tail_standard=None):
    """Bound signed transmitted power after a common pilot-constrained stop."""
    if outside_segments is not None and (type(outside_segments) is not int or outside_segments<1):
        raise ValueError("positive integer outside subdivisions required")
    if type(core_order) is not int or core_order not in (1,2):
        raise ValueError("choose first or second order core transfer")
    if core_angle_panels is not None:
        if type(core_angle_panels) is not int or core_angle_panels < 1:
            raise ValueError("positive integer core angle subdivision count required")
    if common_geometry is not True or observation["kind"]!=meter["kind"]:
        return dict(status="unresolved",reason="confirm common geometry and matching provenance")
    if "response_W" in meter or "fixed_W" in meter:
        raise ValueError("the film supplies the response and threshold")
    if _number(design["target_nm"])!=_number(meter["anchor_nm"]):
        raise ValueError("align the spectral and film reference wavelengths")
    if not 1e-12<=_number(pilot_risk)<1:
        raise ValueError("reserve a pilot risk")
    source = deepcopy(meter)
    outside = source.get("outside")
    knots = source["offsets_nm"]
    center = [source["anchor_nm"]]*2
    # Neutral coefficients for the legacy count interface. Collect the
    # whole feasible set before any linear objective is applied.
    source["response_W"] = [0]*(2*len(knots))
    bands = ["core"]
    windows,partitions = {},{}
    if outside:
        bands = outside["guard"]["bands"]
        for key,row in outside["lines"].items():
            if set(row) not in ({"wavelength_nm"},{"wavelength_nm","density_nm"}):
                raise ValueError("give only outside wavelength and optional power density")
            nodes,power = _spectrum(row)
            if power is None:
                windows[key] = [row["wavelength_nm"]]*2
            else:
                windows[key] = [row["wavelength_nm"][i] for i in (0,-1)]
                if outside_segments is not None:
                    partitions[key] = _partition(nodes,power,outside_segments)
            row["response_W"] = 0
    vertices = set()
    audit = _solve(calibration=calibration,meter=source,panels=panels,collect=vertices,tail_standard=tail_standard)
    audit.pop("residual_W",None)
    risk = _number(audit["combined_risk"])+_number(pilot_risk)
    if risk>=1:
        raise ValueError("combined risk must be below one")
    report = dict(spectrum=audit,alpha=_span([risk])[1],bands_nm=windows)
    if not vertices or "holdout" not in audit:
        return dict(report,status=audit["status"])
    ordered = sorted(vertices)
    audit.update(source=meter["source"],kind=meter["kind"],offsets_nm=knots,
                 mixture_axes=meter["mixture_axes"],bands=bands,
                 fit_vertices=[list(map(str,v)) for v in ordered])
    pilot = prepare(**observation,alpha=pilot_risk)
    report["pilot"] = pilot
    if pilot["status"]!="prepared":
        return dict(report,status=pilot["status"])
    core = tuple(_number(center[0])+_number(x) for x in (knots[0],knots[-1]))
    columns = _band_columns(audit,windows,1,core,partitions)
    report["outside_segments"] = outside_segments
    args = dict(source=meter["source"],kind=meter["kind"],center_nm=center,
                knots=[[x,0,1] for x in knots],segments=segments)
    profile = QuadraticProfile(**args) if core_order==2 else Profile(**args,missing_fraction=0)
    report["core_order"] = core_order
    states = [(i,axis) for i in range(len(knots)) for axis in meter["mixture_axes"]]
    report["core_angle_panels"] = core_angle_panels or design.get("angle_panels",16)
    return _propagate(report,profile,states,ordered,design,assessment,subtiles,
                      scale_range,center,segments,outside_columns=columns,
                      core_angle_panels=core_angle_panels)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
