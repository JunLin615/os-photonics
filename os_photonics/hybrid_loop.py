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
    fitted = settings.get("mechanics",{}).get("fitted",False)
    explicit = any("vertices_nm" in layer for layer in band["parameters"].get("layers",[]))
    if fitted and (not explicit or settings.get("finite_clad") is None or axial_slices is not None):
        raise ValueError("fitted mechanics needs explicit vertices, finite_clad and pre-sliced layers")
    if explicit and "mechanics" in settings and not fitted:
        raise ValueError("use fitted mechanics for explicit transverse vertices")
    if axial_slices is not None and "shared" in (settings.get("lead_mechanics") or {}):
        from .hybrid_contact import partition
        band,settings = partition(band,settings,axial_slices)
    elif axial_slices is not None:
        from .hybrid_solid import slices
        split = slices(band=band,mechanics=settings["mechanics"],materials=settings["materials"],
                       counts=axial_slices,finite_clad=settings.get("finite_clad"),
                       section_k_W_mK=settings.get("section_k_W_mK"))
        band = split.pop("band")
        settings = dict(settings,**split)
    if settings.get("finite_clad") is not None:
        from .hybrid_solid import finite_columns
        layers = band["parameters"]["layers"]
        hosts = settings["finite_clad"]
        if not settings.get("transverse") or len(hosts)!=len(layers):
            raise ValueError("use transverse and one finite host per section")
        columns = [dict(layer,column_index=finite_columns(layer,host))
                   for layer,host in zip(layers,hosts)]
        band = dict(band,parameters=dict(band["parameters"],layers=columns))
    cold = hybrid_band.solve(**band)
    result = hybrid_heat.steady(cold=cold,**settings,**receiver)
    result.update(physics_source=physics_source,output_drive=None,output_power=None)
    if result["status"]=="converged":
        hot = result["returned"]["report"]
        drive = dict(receiver,reference_planes_nm=hot["tables"][0]["reference_planes_nm"])
        if "modal_return" in result["returned"]:
            drive["lines"] = result["returned"]["modal_return"]["loaded_lines"]
        result.update(output_drive=drive,output_power=port_receiver.heat(
            report=hot,heat_fraction=settings["heat_fraction"],**drive))
    return result


if __name__=="__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
