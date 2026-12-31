"""Synthetic 45 degree splitter. Requires OS Optics, no network or catalog."""
from decimal import Decimal
import json
import math

from os_optics import builders, validate, ValidationRequest, EngineConfiguration
from os_optics.contracts import (BeamSplitterInteraction, CircularAperture, EngineeringComponentSnapshot,
                                 JonesVector, PlaneSurface, Pose3D, ProjectSnapshot, TabulatedCoating)
from os_optics._vendor.shared_contracts.design_catalog import PublicCoatingV1
from os_photonics import optics_coating, solve
from os_photonics.utilities import guide

case = guide("optics_coating")["example"]
report = optics_coating.solve(**case)
model = TabulatedCoating.model_validate_json(json.dumps(report["engine_coating"]))
declared = PublicCoatingV1.model_validate_json(json.dumps(report["project_coating"]))
assert declared.band_at(Decimal(532), Decimal(45)) is not None
assert declared.band_at(Decimal(550), Decimal(45)) is None

surface = PlaneSurface(surface_id="film", origin_mm=(0., 0., 0.), normal=(0., 0., 1.),
                       aperture=CircularAperture(radius_mm=10.),
                       interaction=BeamSplitterInteraction(coating=model))
splitter = EngineeringComponentSnapshot(
    instance_id="BS", role="beam_splitter", surfaces=(surface,),
    pose=Pose3D.from_axis_direction((20., 0., 0.), (-math.sqrt(.5), math.sqrt(.5), 0.)))
observations = (
    builders.observation_plane("R", position=(20., 20., 0.), normal=(0., 1., 0.), radius_mm=5.),
    builders.observation_plane("T", position=(40., 0., 0.), normal=(1., 0., 0.), radius_mm=5.))

for wave in (532., 526., 550.):
    for pol, angle in (("p", 0.), ("s", 90.)):
        laser = builders.laser("in", wavelength_nm=wave, power_W=.001,
                               polarization=JonesVector.linear(angle))
        project = ProjectSnapshot(components=(laser, splitter), observations=observations)
        result = validate(ValidationRequest(project=project, configuration=EngineConfiguration(
            run_layout=False, run_control=False)))
        held = any(issue.code.value == "COATING_OUT_OF_RANGE" for issue in result.issues)
        if wave == 550:
            assert held
            print(wave, pol, "uncovered")
            continue
        assert not held
        direct = solve(dict(case["stack"], task="film", wavelength_nm=wave, angle_deg=45,
                            polarization=pol))["result"]
        power = {}
        for plane in result.observations:
            arrival, = plane.arrivals
            key = plane.observation_id
            power[key] = arrival.beam.power_W
            assert abs(power[key]/.001-direct[key]) <= (1e-12 if wave == 532 else case["power_atol"])
        print(wave, pol, power)
