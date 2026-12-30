"""Runnable stdin examples for selected installed Python utilities."""
from importlib import resources
from pathlib import Path


def _records():
    ideal = [[1,0,0],[0,1,0],[0,0,1]]
    def reading(incident,co,cross):
        return dict(incident_W=[incident]*2,co_W=[.9*incident*(co+.05*cross)]*2,
                    cross_W=[.9*incident*(cross+.05*co)]*2)
    return {
        "pupil_limits": ("bounds","voxfocus",dict(
            source="synthetic two-angle split pupil",shared_radial_mask=True,
            max_lost_fraction=.5,pilot_interval=[.45,.55],
            target=[dict(angle_deg=40,incident_W=1,transmitted_W=.1),
                    dict(angle_deg=50,incident_W=1,transmitted_W=.9)],
            pilot=[dict(angle_deg=40,incident_W=1,transmitted_W=.2),
                   dict(angle_deg=50,incident_W=2,transmitted_W=1.6)])),
        "paired": ("solve","paired",dict(
            source="synthetic",configuration_a="A",configuration_b="B",
            budget_source="exact control",kind="synthetic",gain_range=[0,2],offset_range=[-.25,.25],
            rows=[dict(id=key,A=a,B=b,error_A=0,error_B=0,split=split)
                  for key,a,b,split in (("center",.5,.5,"fit"),("left",.25,.375,"holdout"),
                                         ("right",.75,.875,"holdout"))])),
        "count_limits": ("solve","growthcover",dict(
            source="synthetic paired counts",kind="synthetic",alpha=.05,linear_poisson=True,
            frames=[dict(id="one",count=100,reference_count=4,unit_ratio=[50,50],
                         independent_dark_free=True)])),
        "partial_mueller": ("total_return","res2",dict(
            source="synthetic exact",elements=[0,0,.8,0,0,0],radius=0,
            stokes_quv=[0,.6,.8],unpolarized_return=5/9)),
        "mueller_holdout": ("compare","res2",dict(
            fit=dict(elements=[.8,.4,.5,.5,0,0],source="synthetic six entries",
                     entry_box=[[.8,.8],[0,.8],[.5,.5],[.5,.5],[0,0],[0,0]]),
            holdout=dict(source="synthetic independent",matched=True,saturated=False,
                         leak_over_parallel=[.05,.05],p=reading(.001,.7,.2),s=reading(.00025,.1,0)))),
        "ringgrid": ("map_rings","miefocus",dict(
            source="synthetic circular source",rings=[dict(rho_nm=1,z_nm=.5,watts=.001)],
            center_m=[0,0,0],axes_bench=ideal,absorbed_W=.001,
            grid=dict(frame="bench",shape=[2,2,1],origin_m=[-2e-9,-2e-9,0],
                      spacing_m=[2e-9,2e-9,1e-9]))),
        "additivity": ("solve","additivity",dict(
            source="synthetic",reference="relative flux",wavelength_nm=525,
            equal_incoherent=True,unsaturated=True,knots=[[1,.005,0]],apparent_T=[.5])),
        "standing": ("bounds","cubewave",dict(
            source="synthetic",axis=[0,0,1],ratio=1.,visibility=.5,
            device=dict(task="cubewave",pitch_nm=4,wavelength_nm=640,
                        cells=[dict(ijk=[0,0,0],n=[1.6,.04])],force_irradiance_W_m2=1000.)))
    }


def guide(name=None):
    """List entry points or read one bundled guide and a synthetic input."""
    records = _records()
    catalog = {key:dict(module="os_photonics."+key,function=fn,guide=file+".md",
                        requires_node=key=="standing") for key,(fn,file,_) in records.items()}
    if name is None:
        return catalog
    if not isinstance(name,str) or name not in catalog:
        raise ValueError("choose a module from --python-guide")
    filename = catalog[name]["guide"]
    try:
        page = resources.files("os_photonics.guides").joinpath(filename)
    except ModuleNotFoundError:
        page = Path(__file__).resolve().parents[1]/"docs"/filename
    return dict(catalog[name],example=records[name][2],markdown=page.read_text(encoding="utf8"))
