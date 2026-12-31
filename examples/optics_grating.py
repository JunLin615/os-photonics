"""Check native ray orders against synthetic RCWA. Requires OS Optics."""
import json
import math

from os_optics import builders, validate, ValidationRequest, EngineConfiguration
from os_optics.contracts import (CircularAperture, DiffractionGratingInteraction,
                                 EngineeringComponentSnapshot, JonesVector, PlaneSurface, Pose3D, ProjectSnapshot)
from os_photonics import order_bank, optics_grating

bank = order_bank.solve(source="synthetic strips", solver="rcwa", harmonics=[5, 9], tolerance=.003,
    geometry=dict(period_nm=900, layers=[dict(thickness_nm=150, segments=[[150, "a"], [300, "b"], [450, "c"]])]),
    nodes=[dict(wavelength_nm=w, angle_deg=a, materials={"a":1, "b":[1.4,.02], "c":1.2})
           for w in (600, 750) for a in (-12, 12)])
for side in ("T", "R"):
    mode = optics_grating.convert(bank, side=side)
    native = DiffractionGratingInteraction.model_validate_json(json.dumps(mode))
    normal = (0., 0., 1. if side == "T" else -1.)
    face = PlaneSurface(surface_id="grid", origin_mm=(0., 0., 0.), normal=normal,
                        aperture=CircularAperture(radius_mm=10.), interaction=native)
    grid = EngineeringComponentSnapshot(instance_id="G", role="other_optical", pose=Pose3D(), surfaces=(face,))
    angle = math.radians(-12)
    d = (math.sin(angle), 0., math.cos(angle))
    for pol, linear in ((0, 0.), (1, 90.)):
        for w in (600, 750, 670):
            laser = builders.laser("in", wavelength_nm=float(w), power_W=.001, direction=d,
                                   position=tuple(-20*x for x in d), up=(0.,1.,0.),
                                   polarization=JonesVector.linear(linear))
            result = validate(ValidationRequest(project=ProjectSnapshot(components=(laser,grid)),
                              configuration=EngineConfiguration(run_layout=False, run_control=False)))
            rows = {r.order:r for r in result.grating_orders if r.propagation == "PROPAGATING"}
            assert rows
            if w == 670:
                assert all(r.power_W is None for r in rows.values())
                continue
            node = next(n for n in bank["nodes"] if n["input"]["wavelength_nm"] == w and n["input"]["angle_deg"] == -12)
            reference = {o["m"]:o for o in node["orders"] if o["side"] == side}
            assert rows.keys() == reference.keys()
            for m, r in rows.items():
                assert math.dist(r.direction, reference[m]["direction"]) < 1e-10
                assert abs(r.power_W-.001*abs(complex(*reference[m]["jones"][pol][pol]))**2) < 1e-14
                assert r.phase_state == "UNKNOWN"
            print(side, pol, w, len(rows), sum(r.power_W for r in rows.values()))
