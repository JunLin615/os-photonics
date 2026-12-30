"""One spectral mass vector with a calibrated Stokes state per basis function."""
import json
import sys

from fractions import Fraction
from .pupil_counts import prepare
from .pupil_profile import Profile
from .pupil_spectrometer import compare
from .pupil_stokes import SharedMonitor
from .sector_pupil import _number


def solve(*, design, assessment, spectrometer, observation, alpha, common_geometry,
          center_nm=None, scale_range=(1,1), subtiles=(1,1), segments=1):
    """Propagate fit-only source masses to a pilot-constrained signed power residual."""
    return _solve(design=design,assessment=assessment,spectrometer=spectrometer,
                  observation=observation,alpha=alpha,common_geometry=common_geometry,
                  center_nm=center_nm,scale_range=scale_range,subtiles=subtiles,segments=segments)


def _solve(*, design, assessment, spectrometer, observation, alpha, common_geometry,
           center_nm=None, scale_range=(1,1), subtiles=(1,1), segments=1, guard_transfer=None):
    if common_geometry is not True:
        return dict(status="unresolved", reason="unconfirmed common pupil and reference axes")
    if "alpha" in observation or "alpha" in spectrometer or not 2e-12 <= _number(alpha) < 1:
        raise ValueError("use one family risk in [2e-12,1)")
    if not {"basis_stokes","mixture_axes"} & spectrometer.keys() or "photon_anchor_nm" not in spectrometer:
        raise ValueError("supply spectral states and photon response calibration")
    audit = compare(**spectrometer, alpha=alpha/2)
    prepared = prepare(**observation, alpha=alpha/2)
    report = dict(spectrum=audit, pilot=prepared, alpha=alpha)
    if "profile" not in audit:
        return dict(report, status=audit["status"])
    if prepared["status"] != "prepared":
        return dict(report, status=prepared["status"])
    if center_nm is None:
        center_nm = [spectrometer["photon_anchor_nm"]]*2
    model = Profile(**audit["profile"], center_nm=center_nm, segments=segments)
    if "mixture_axes" in spectrometer:
        states = [(i,state) for i in range(len(model.hats)) for state in spectrometer["mixture_axes"]]
        vertices = []
        for ray in audit["component_rays"]:
            weights = list(map(int,ray))
            total = sum(weights)
            vertices.append(tuple(Fraction(v,total) for v in weights))
    else:
        states = list(enumerate(spectrometer["basis_stokes"]))
        vertices = model.vertices
    return _propagate(report,model,states,vertices,design,assessment,subtiles,scale_range,
                      center_nm,segments,guard_transfer=guard_transfer)


def _propagate(report, model, states, vertices, design, assessment, subtiles, scale_range,
               center_nm, segments, guard_transfer=None, outside_columns=None, core_angle_panels=None):
    audit,prepared = report["spectrum"],report["pilot"]
    monitor = SharedMonitor(**design)
    cells,angles,keys = monitor._geometry(subtiles)
    if core_angle_panels is None:
        core_angle_panels = design.get("angle_panels",16)
    table = {key:model.components(stack=design["stack"], polarization=key[0], angle_deg=key[1:],
                                  scale_range=scale_range, panels=core_angle_panels)
             for key in keys}
    # Prepare fitted mask constraints once on the original design.
    feasible = []
    for readings in prepared["reading_family"]:
        _, args = monitor._constraints(readings=readings, **assessment)
        if args is not None:
            feasible.append(args)
    if not feasible:
        return dict(report,status="incompatible",reason="pilot")
    components = []
    for i,(q,u,_) in states:
        selected = {key:(side[0][i],side[1][i]) for key,side in table.items()}
        optics = monitor._with_transfer(subtiles,cells,angles,selected,{})
        low,high = optics._responses((q,u))
        if model.missing and guard_transfer is None:
            # The same scalar mask acts on all colors. Mix the core
            # with an arbitrary passive response before mask optimization.
            limit = _number(optics._metadata["limit"])
            watts = [row[0] for row in optics._film]
            e = model.missing
            low = [min(a,(1-e)*a-e*w*limit) for a,w in zip(low,watts)]
            high = [max(b,(1-e)*b+e*w*(1-limit)) for b,w in zip(high,watts)]
        components.append((low,high))

    if guard_transfer is not None:
        mixes = guard_transfer(optics,angles,scale_range)
    if outside_columns is not None:
        components.extend(outside_columns(optics,angles,scale_range))
    def mix(vertex):
        # Every fixed mask gives a linear functional on the same mass
        # polytope. Sum colors before optimizing the stop.
        return [[sum(w*t for w,t in zip(vertex,values))
                 for values in zip(*(pair[j] for pair in components))] for j in (0,1)]

    rows = []
    for vertex in vertices:
        envelopes = mix(vertex)
        # Fixed-stop powers are affine in the guard weights at any
        # core vertex. Optimize the same mask once per vertex pair.
        cases = [envelopes] if guard_transfer is None else mixes(envelopes)
        estimates = [optics._estimate(case,*args)["residual_W"]
                     for case in cases for args in feasible]
        rows.append([min(a for a,b in estimates),max(b for a,b in estimates)])
    lo,hi = min(a for a,b in rows),max(b for a,b in rows)
    if outside_columns is not None:
        # Condition on each extremizing power vertex before removing
        # registration. Re-optimize over all feasible pilot panels.
        endpoints = []
        for side,extreme in enumerate((min,max)):
            index = extreme(range(len(rows)),key=lambda i:rows[i][side])
            envelope = mix(vertices[index])
            aligned = extreme(optics._estimate(envelope,c,0,0)["residual_W"][side]
                              for c,_,_ in feasible)
            endpoints.append(dict(vertex=index,aligned_W=aligned,
                                  component_W=[float(sum(pair[side])) for pair in components]))
        report["endpoints"] = endpoints
    decision = "below" if hi < 0 else "above" if lo > 0 else "unresolved"
    status = decision if audit["status"]=="not_excluded" else audit["status"]
    return dict(report,status=status,conditional_decision=decision,residual_W=[lo,hi],
                vertex_residual_W=rows,recipe=monitor.recipe(),center_nm=center_nm,
                scale_range=scale_range,subtiles=subtiles,segments=segments)


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
