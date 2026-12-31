"""Check native ray orders against synthetic RCWA. Requires OS Optics."""
import json
import math

from os_optics import builders, validate, ValidationRequest, EngineConfiguration
from os_optics.contracts import (CircularAperture, DiffractionGratingInteraction,
                                 EngineeringComponentSnapshot, JonesVector, PlaneSurface, Pose3D, ProjectSnapshot)
from os_photonics import order_bank, optics_grating

bank = order_bank.solve(source="synthetic strips", include_layer_absorption=True, solver="rcwa", harmonics=[5, 9], tolerance=.003,
    geometry=dict(period_nm=900, layers=[dict(thickness_nm=150, segments=[[150, "a"], [300, "b"], [450, "c"]])]),
    nodes=[dict(wavelength_nm=w, angle_deg=a, materials={"a":1, "b":[1.4,.02], "c":1.2})
           for w in (600, 750) for a in (-12, 12)])
budget = optics_grating.budgets(bank,balance_atol=1e-12)
for side in ("T", "R"):
    mode = budget[side]
    native = DiffractionGratingInteraction.model_validate_json(json.dumps(mode))
    normal = (0., 0., 1. if side == "T" else -1.)
    face = PlaneSurface(surface_id="grid", origin_mm=(0., 0., 0.), normal=normal,
                        aperture=CircularAperture(radius_mm=10.), interaction=native)
    grid = EngineeringComponentSnapshot(instance_id="G", role="other_optical", pose=Pose3D(), surfaces=(face,))
    for incidence in (-12,12):
        angle = math.radians(incidence)
        d = (math.sin(angle), 0., math.cos(angle))
        for linear in (0.,37.,90.):
            weights = [math.cos(math.radians(linear))**2,math.sin(math.radians(linear))**2]
            for w in (600, 750, 670):
                laser = builders.laser("in", wavelength_nm=float(w), power_W=.001, direction=d,
                                       position=tuple(-20*x for x in d), up=(0.,1.,0.),
                                       polarization=JonesVector.linear(linear))
                result = validate(ValidationRequest(project=ProjectSnapshot(components=(laser,grid)),
                                  configuration=EngineConfiguration(run_layout=False, run_control=False)))
                rows = {r.order:r for r in result.grating_orders if r.propagation == "PROPAGATING"}
                assert rows
                sinks = result.power_budget.lines[0].sinks
                if w == 670:
                    assert abs(sinks["UNMODELLED_RESPONSE"]-.001)<1e-14
                    assert all(r.power_W is None for r in rows.values())
                    continue
                node = next(n for n in bank["nodes"] if n["input"]["wavelength_nm"] == w and n["input"]["angle_deg"] == incidence)
                reference = {o["m"]:o for o in node["orders"] if o["side"] == side}
                assert rows.keys() == reference.keys()
                def watts(order):
                    return .001*sum(weights[i]*abs(complex(*order["jones"][i][i]))**2 for i in range(2))
                absorbed = .001*sum(v*sum(node["layer_absorption"][axis]) for v,axis in zip(weights,"ps"))
                other = sum(watts(o) for o in node["orders"] if o["side"]!=side)
                assert abs(sinks["ELEMENT_TRANSMISSION_LOSS"]-absorbed)<1e-14
                assert abs(sinks["UNMODELLED_RESPONSE"]-other)<1e-14
                for m, r in rows.items():
                    assert math.dist(r.direction, reference[m]["direction"]) < 1e-10
                    assert abs(r.power_W-watts(reference[m])) < 1e-14
                    assert r.phase_state == "UNKNOWN"
                print(side, incidence, linear, w, absorbed, len(rows), sum(r.power_W for r in rows.values()))
