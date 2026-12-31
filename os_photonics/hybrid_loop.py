"""Reusable steady guide project with a checked output drive and saved section fields."""
import json
import sys


def solve(*, band, receiver, settings, physics_source, axial_slices=None):
    if not isinstance(physics_source,str) or not physics_source.strip():
        raise ValueError("identify the Physics source or revision")
    try:
        import os_physics
        import numpy
        import scipy
    except ImportError as exc:
        return dict(status="missing_dependency",package=exc.name)
    from . import hybrid_band, hybrid_heat, port_receiver
    if set(receiver)!={"channels","reference_planes_nm","source","lines","power_unit","phase"}:
        raise ValueError("supply a complete incident drive")
    if "mechanics" in settings and settings["mechanics"]["solid"]["kind"]!="solid":
        raise ValueError("mechanics requires a linear solid")
    if axial_slices is not None:
        from .hybrid_solid import slices
        split = slices(band=band,mechanics=settings["mechanics"],materials=settings["materials"],
                       counts=axial_slices)
        band = split.pop("band")
        settings = dict(settings,**split)
    cold = hybrid_band.solve(**band)
    result = hybrid_heat.steady(cold=cold,**settings,**receiver)
    result.update(physics_source=physics_source,output_drive=None,output_power=None)
    if result["status"]=="converged":
        hot = result["returned"]["report"]
        drive = dict(receiver,reference_planes_nm=hot["tables"][0]["reference_planes_nm"])
        result.update(output_drive=drive,output_power=port_receiver.heat(
            report=hot,heat_fraction=settings["heat_fraction"],**drive))
    return result


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
