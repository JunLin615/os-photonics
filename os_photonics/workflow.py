"""Compose selected installed operations using JSON data links, without eval."""
from importlib import import_module
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import nullcontext

_OPERATIONS = {
    "tetra_bias": ("step","expose"),
    "tetra_clock": ("simulate",),
    "tetra_transport": ("step",),
    "tetra_vector": ("modes", "synthesize", "project", "step", "junction", "trace", "cascade", "radiate", "sidewall",
                     "wall_operator", "wall_chain"),
    "space_envelope": ("solve",),
    "supplier_fringe": ("solve",),
    "space_registration": ("map_heat", "thermal_step", "thermal_network"),
    "space_spectrum": ("solve", "response"),
    "tetra_mesh": ("load", "box", "validate", "refine"),
    "tetra_wave": ("solve",),
    "tetra_radiation": ("solve", "project"),
    "tetra_network": ("solve", "convert"),
    "tetra_guide": ("section", "modes", "overlap", "solve"),
    "tetra_heat": ("solve",),
    "tetra_device": ("solve",),
    "tetra_ports": ("solve",),
    "kernel": ("vectorchannel", "film", "supplier_receiver", "beam", "design", "coating_batch"),
    "space_paths": ("solve", "ghosts", "discover"),
    "comb_meter": ("detect", "calibrate"),
    "space_comb": ("bench", "solve", "gates", "echoes"),
    "film_frozen": ("update","check","rebook","amend"),
    "patch_feedback": ("solve","response"),
    "hybrid_flow": ("solve",),
    "space_coated": ("solve",),
    "patch_circuit": ("solve","response","thermal"),
    "space_cavity": ("solve","advance"),
    "hybrid_elastic": ("solve","advect"),
    "patch_link": ("solve","response"),
    "hybrid_inertia": ("solve","advance","follow"),
    "space_plate": ("solve","bend","calibrate"),
    "patch_delay": ("solve",),
    "hybrid_impact": ("solve","impact","shear","transport"),
    "space_pixel": ("solve","calibrate"),
    "patch_return": ("solve",),
    "hybrid_dynamic": ("advance","transport","solve"),
    "space_beat": ("solve","calibrate"),
    "patch_conjugate": ("solve",),
    "hybrid_track": ("solve",),
    "space_shutter": ("solve",),
    "patch_motion": ("solve",),
    "hybrid_slide": ("solve",),
    "space_imaging": ("solve",),
    "patch_body": ("solve","scatter"),
    "hybrid_wedge": ("solve","network"),
    "space_exposure": ("solve",),
    "patch_bend": ("solve",),
    "hybrid_local": ("solve","partition"),
    "space_sweep": ("solve",),
    "patch_support": ("solve",),
    "space_transit": ("solve",),
    "patch_beam": ("solve","steady"),
    "space_motion": ("solve",),
    "space_network": ("solve",),
    "rcwa_patch_stack": ("solve",),
    "patch_thermal": ("steady",),
    "space_dynamic": ("solve",),
    "rcwa_patch": ("solve","expose"),
    "rcwa": ("conical",),
    "rcwa_receiver": ("expose",),
    "hybrid_loop": ("solve",),
    "hybrid_fiber": ("solve","thermal_band"),
    "hybrid_band": ("solve",),
    "hybrid_facet": ("solve","drive"),
    "yee_assembly": ("transient","steady","refine"),
    "film_campaign": ("solve",),
    "yee_volume": ("resolve", "project", "steady", "band"),
    "yee_feedback": ("solve", "connect", "loaded", "terminate"),
    "film_feedback": ("solve", "screen", "conduction"),
    "space_field": ("solve", "register"),
    "film_array": ("design", "solve", "screen", "fit"),
    "space_relay": ("register", "solve", "bench"),
    "film_readings": ("ingest",),
    "stack_templates": ("project","spectrum"),
    "stack_store": ("expose", "project", "summary", "detect", "external", "heat"),
    "stack_experiment": ("network",),
    "space_feedback": ("solve",),
    "film_clocks": ("ingest","replay","confidence"),
    "film_lots": ("solve","joint_jitter"),
    "film_grid": ("solve","recipes"),
    "film_acquisition": ("solve",),
    "film_yield": ("solve",),
    "mueller_scan": ("solve",),
    "film_map": ("solve","forecast","probes","update"),
    "film_batch": ("solve","select","validate"),
    "yee_stack": ("solve", "freeze", "illuminate", "project", "leads"),
    "yee_remote": ("solve", "receive"),
    "receiver_store": ("write", "detect", "project"),
    "yee_current": ("solve",),
    "port_receiver": ("feedback", "solve"),
    "film_tensor": ("solve", "transfer", "current_range"),
    "film_instrument": ("propagate", "read", "calibrate", "compare"),
    "film_screen": ("records", "screen"),
    "supplier_band": ("solve",),
    "supplier_area": ("solve",),
    "supplier_phase": ("records", "register", "receive", "joint"),
    "patch_table": ("reduce", "read", "receive", "expose"),
    "space_guide": ("frames", "heat", "solve"),
    "space_bend": ("solve", "path"),
    "space_grid": ("project", "partition"),
    "port_load": ("thermal", "validate", "trace", "optics"),
    "yee_modes": ("receive", "transfer"),
    "yee_geometry": ("build", "spectrum", "tensors"),
    "yee_frequency": ("solve",),
    "space_link": ("propagate", "path"),
    "yee3d": ("sheet_drives", "solve", "train", "directions", "probe_spectrum"),
}


def catalog():
    """List supported operations without importing optional dependencies."""
    return [m+"."+f for m, names in _OPERATIONS.items() for f in names]


def _expand(value, saved):
    if isinstance(value, list):
        return [_expand(v,saved) for v in value]
    if not isinstance(value, dict):
        return value
    if set(value) != {"$result"}:
        return {k:_expand(v,saved) for k,v in value.items()}
    path = value["$result"]
    if not isinstance(path,list) or not path:
        raise ValueError("use a nonempty result path")
    if callable(saved):
        return saved(tuple(path))
    target = saved
    for key in path:
        if isinstance(target,dict) and isinstance(key,str) and key in target:
            target = target[key]
        elif isinstance(target,(list,tuple)) and type(key) is int and 0 <= key < len(target):
            target = target[key]
        else:
            raise ValueError(f"missing result path {path}")
    return target


def _copy(data):
    return json.loads(json.dumps(data, allow_nan=False))


def _references(value):
    if isinstance(value, dict):
        if set(value) == {"$result"}:
            path = value["$result"]
            if not isinstance(path, list) or not path or not isinstance(path[0], str):
                raise ValueError("invalid result path")
            if any(type(k) not in (str, int) for k in path):
                raise ValueError("expected string keys and integer indices")
            yield tuple(path)
            return
        value = value.values()
    elif not isinstance(value, list):
        return
    for child in value:
        yield from _references(child)


def solve(*, steps, outputs=None, spool_bytes=None, select_spool=False):
    """Execute ordered calls. Completion describes execution only, never acceptance."""
    return _run(steps, outputs, spool_bytes, select_spool, {})


def bound(receivers, *, steps, outputs=None, spool_bytes=None, select_spool=False):
    """Bind caller-selected, read-only receiver directories outside the JSON job."""
    if not isinstance(receivers,dict) or not receivers:
        raise ValueError("expected receiver aliases")
    return _run(steps, outputs, spool_bytes, select_spool, receivers)


def _run(steps, outputs, spool_bytes, select_spool, receivers):
    if not isinstance(steps,list) or not steps:
        raise ValueError("expected a nonempty step list")
    if spool_bytes is not None and (type(spool_bytes) is not int or spool_bytes < 0):
        raise ValueError("expected nonnegative spool_bytes")
    if type(select_spool) is not bool or (select_spool and spool_bytes is None):
        raise ValueError("select_spool requires a disk budget")
    projections = {}
    last = {}
    store_last = {}
    for alias in receivers:
        if not isinstance(alias,str) or not alias.strip():
            raise ValueError("expected nonempty receiver alias")
        store_last[alias] = -1
    names = []
    for i, step in enumerate(steps):
        name = step["id"]
        if not isinstance(name,str) or not name.strip() or name in last or name in receivers or step["call"] not in catalog():
            raise ValueError("require distinct step names and listed operations")
        if step["call"] == "receiver_store.write":
            if spool_bytes is None:
                raise ValueError("receiver maps require spool_bytes")
            store_last[name] = i
        elif step["call"].startswith("stack_templates."):
            if not step.get("templates"):
                raise ValueError("bind template aliases")
            for alias in [step["receiver"],*step["templates"].values()]:
                if alias not in receivers:
                    raise ValueError("bind read-only receiver and template aliases")
                store_last[alias] = i
        elif step["call"].startswith("stack_store."):
            if step.get("receiver") not in receivers:
                raise ValueError("bind a read-only layered map alias")
            store_last[step["receiver"]] = i
        elif step["call"] in ("receiver_store.detect", "receiver_store.project"):
            if step.get("receiver") not in store_last:
                raise ValueError("expected a prior receiver_store.write step")
            store_last[step["receiver"]] = i
            if step["call"] == "receiver_store.project":
                if step.get("template") not in store_last:
                    raise ValueError("expected a prior receiver template")
                store_last[step["template"]] = i
        for path in _references(step["arguments"]):
            ref = path[0]
            projections[path] = i
            if ref not in last:
                raise ValueError(f"missing prior step {ref}")
            last[ref] = i
        names.append(name)
        last[name] = i
    template = outputs if outputs is not None else {n:{"$result":[n]} for n in names}
    for path in _references(template):
        ref = path[0]
        projections[path] = len(names)
        if ref not in last:
            raise ValueError(f"missing output {ref}")
        last[ref] = len(names)

    with TemporaryDirectory() if spool_bytes is not None else nullcontext() as directory:
        stores = {k:(Path(path),None) for k,path in receivers.items()}
        saved = {}
        size = peak = 0

        requested = {}
        for path in projections:
            requested.setdefault(path[0], []).append(path)

        def save(key, filename, data):
            nonlocal size, peak
            path = Path(directory) / filename
            with path.open("wb") as stream:
                for chunk in json.JSONEncoder(allow_nan=False).iterencode(data):
                    size += len(chunk)
                    if size > spool_bytes:
                        raise ValueError(f"spool_bytes exceeded at {name}")
                    stream.write(chunk.encode("ascii"))
            peak = max(size, peak)
            saved[key] = path

        def expand(template):
            if select_spool:
                cache = {}
                def load(path):
                    if path not in cache:
                        with saved[path].open(encoding="ascii") as stream:
                            cache[path] = json.load(stream)
                    return cache[path]
                return _expand(template, load)
            refs = dict.fromkeys(p[0] for p in _references(template))
            for key in refs:
                if directory:
                    with saved[key].open(encoding="ascii") as stream:
                        refs[key] = json.load(stream)
                else:
                    refs[key] = saved[key]
            return _expand(template, refs)

        for i, (name, step) in enumerate(zip(names, steps)):
            args = _copy(expand(step["arguments"]))
            for key in list(saved):
                if (projections if select_spool else last)[key] == i:
                    old = saved.pop(key)
                    if directory:
                        size -= old.stat().st_size
                        old.unlink()
                    del old
            if "page_size" in step:
                if (step["call"] != "kernel.beam" or not select_spool or
                        set(args) != {"stack", "source", "rays"} or not isinstance(args["rays"], list)):
                    raise ValueError("page_size requires select_spool and a stack beam with source and rays")
                _beam_paths(args, step["page_size"], requested.get(name, ()), i, save)
                del args
                continue
            try:
                if step["call"] == "receiver_store.write":
                    from . import receiver_store
                    dest = Path(directory)/f"receiver-{i}"
                    value = receiver_store.write(dest, max_bytes=spool_bytes-size, **args)
                    if not value["complete"]:
                        return dict(status="no_fields", step=name, executed=names[:i],
                                    summary=value["summary"])
                    stores[name] = dest, value["bytes"]
                    size += value["bytes"]
                    peak = max(peak, size)
                elif step["call"].startswith("stack_templates."):
                    from . import stack_templates
                    files = {k:stores[v][0] for k,v in step["templates"].items()}
                    operation = getattr(stack_templates,step["call"].split(".")[1])
                    value = operation(stores[step["receiver"]][0],files=files,**args)
                elif step["call"].startswith("stack_store."):
                    from . import stack_store
                    operation = getattr(stack_store, step["call"].split(".")[1])
                    value = operation(stores[step["receiver"]][0], **args)
                elif step["call"] == "receiver_store.project":
                    from . import receiver_store
                    value = receiver_store.project(stores[step["receiver"]][0],
                                                   stores[step["template"]][0], **args)
                elif step["call"] == "receiver_store.detect":
                    from . import receiver_store
                    value = receiver_store.detect(stores[step["receiver"]][0], **args)
                else:
                    value = _invoke(step["call"], args)
            except ModuleNotFoundError as exc:
                if (exc.name or "").split(".")[0] not in {
                        "numpy", "scipy", "shapely", "os_optics", "os_physics"}:
                    raise
                return dict(status="missing_dependency", dependency=exc.name,
                            step=name, executed=names[:i])
            del args
            for label in list(stores):
                if store_last[label] == i:
                    from shutil import rmtree
                    dest, used = stores.pop(label)
                    if used is not None:
                        rmtree(dest)
                        size -= used
            if select_spool:
                # Check even unselected leaves without materializing a second full result.
                for _ in json.JSONEncoder(allow_nan=False).iterencode(value):
                    pass
                for j, path in enumerate(requested.get(name, ())):
                    save(path, f"{i}-{j}", _expand({"$result":list(path)}, {name:value}))
            elif directory and last[name] > i:
                save(name, str(i), value)
            else:
                data = _copy(value)
                if last[name] > i:
                    saved[name] = data
                del data
            del value
        result = dict(status="completed", executed=names, results=expand(template))
        if directory:
            result["peak_spool_bytes"] = peak
        return result


def _beam_paths(args, page_size, paths, step, save):
    from .result_pages import _solve
    indexed = {}
    reduced = []
    for j, path in enumerate(paths):
        keys = path[1:]
        if not keys or keys == ("heat",):
            raise ValueError("request compact beam paths when paging")
        offset = (1 if keys[0] == "samples" else
                  2 if keys[:2] in (("heat", "power_W"), ("heat", "points_m")) else None)
        if offset is None:
            reduced.append((j, path))
        else:
            if len(keys) <= offset or type(keys[offset]) is not int or not 0 <= keys[offset] < len(args["rays"]):
                raise ValueError("expected in-range ray index")
            indexed.setdefault(keys[offset], []).append((j, path, offset))

    def emit(start, batch, page):
        for local in range(len(batch)):
            for j, path, offset in indexed.get(start+local, ()):
                keys = list(path[1:])
                keys[offset] = local
                save(path, f"{step}-{j}", _expand({"$result":keys}, page))

    _, summary = _solve(**args, page_size=page_size, emit=emit)
    for j, path in reduced:
        save(path, f"{step}-{j}", _expand({"$result":list(path[1:])}, summary))


def _invoke(operation, args):
    module, function = operation.split(".")
    if module == "yee3d" and function == "train" and set(args).intersection(
            ("resume","output","plane_stream","stop_at")):
        raise ValueError("use the Python train API for binary streams")
    if module == "kernel":
        from . import solve as kernel
        return kernel(dict(args, task=function))["result"]

    call = getattr(import_module("."+module, __package__), function)
    return call(**args)


def pulse_example(*, frequency=False):
    """Synthetic cavity and blank, projected on the same vacuum plane."""
    def ref(*path):
        return {"$result": list(path)}

    grid = dict(shape=[5,6,8], pitch_nm=50)
    waves = [550,600]
    material = dict(source="synthetic", valid_nm=[500,650], epsilon_r=2., sigma_S_m=10.)
    solid = dict(kind="ellipsoid", material="glass", center_nm=[125,150,175],
                 size_nm=[120,130,80])
    geom = dict(grid, materials=dict(glass=material), regions=[solid], samples=3)
    steps = [dict(id="part", call="yee_geometry.build", arguments=geom),
             dict(id="dispersion", call="yee_geometry.spectrum",
                  arguments=dict(geometry=ref("part"), wavelengths_nm=waves))]
    x = [[[1,0]]*6]*5
    y = [[[0,0]]*6]*5
    modes = {key:dict(plane=0, direction="forward", E=fields)
             for key, fields in [("x",[x,y]), ("y",[y,x])]}
    for arm, cells in [("blank",[]), ("sample",ref("part","cells"))]:
        args = dict(grid, source="synthetic", steps=20, courant=.45, cells=cells,
                    probes=[], drives=[dict(axis="x", ijk=[2,3,1], J_A_m2=[1e12]+[0]*19)],
                    plane_readout=dict(planes=[dict(axis="z",index=5)], wavelengths_nm=waves))
        steps.append(dict(id=arm, call="yee3d.solve", arguments=args))
        steps.append(dict(id=arm+"_modes", call="yee_modes.receive", arguments=dict(
            maps=ref(arm,"plane_spectrum","gates",0), index=1., modes=modes)))
    steps.append(dict(id="ratio", call="yee_modes.transfer", arguments=dict(
        signal=ref("sample_modes"), reference=ref("blank_modes"), incident="x")))
    if frequency:
        steps.append(dict(id="open", call="yee_frequency.solve", arguments=dict(
            geometry=ref("part"), wavelengths_nm=[450]+waves, axis="z", index=5,
            modes=modes, incident="x", source="synthetic", nodes=12, pulse=ref("ratio"))))
        return dict(steps=steps, spool_bytes=1000000, outputs=ref("open"))
    return dict(steps=steps, spool_bytes=1000000, outputs=dict(
        volume=ref("part","volume_nm3"), material=ref("dispersion"), ratio=ref("ratio")))


def relay_example():
    """Synthetic native folded imaging, registered gated logs and blind predictions."""
    import numpy as np
    from os_optics import builders as b
    from os_optics.contracts import ProjectSnapshot
    from os_optics.contracts.materials import ConstantIndexMaterial
    from . import film_lots
    from .space_guide import _pairs

    glass = ConstantIndexMaterial(material_id="G", valid_wavelength_nm=(400,800),
                                 refractive_index=1.5, absorption_coefficient_per_mm=0.)
    x,y = (1,0,0),(0,1,0)
    def lens(name, pos):
        return b.singlet_lens(name, r1_mm=.6, r2_mm=-.6, thickness_mm=.05,
                              clear_radius_mm=.13, material="G", position=pos)
    elements = (lens("L1",(.6,0,0)),
                b.mirror_for_reflection("M",position=(1.2,0,0),d_in=x,d_out=y),
                b.mirror_for_reflection("N",position=(1.2,.6,0),d_in=y,d_out=x),
                lens("L2",(1.8,.6,0)))
    project = ProjectSnapshot(components=(b.laser("A",wavelength_nm=600,position=(0,0,0)),*elements),
                materials=(glass,), observations=(b.observation_plane("D",position=(2.4,.6,0),normal=x),))
    grid = (np.arange(64)-31.5)*.004
    spot = np.exp(-(grid**2+grid[:,None]**2)/.025**2)
    modes = np.stack([f[...,None]*p/np.linalg.norm(f)
                      for f in (spot,spot*grid) for p in np.eye(2)])
    route = dict(project=project.model_dump(mode="json",by_alias=True),source="A",
                 train=[e.instance_id for e in elements],observation="D",wavelength_nm=600,
                 pitch_nm=4000,launch=_pairs(modes),collect=_pairs(modes[:2]),
                 routing=_pairs(np.vstack([a*np.eye(2) for a in (.1,.1,.2)])))
    inputs = film_lots.axes_example()
    bench = film_lots.bench_example()
    exposure = bench["exposures"]["bench"]
    exposure["feedback"]["bench"] = {"$result":["relay"]}
    inputs["exposures"]["bench"] = exposure
    plan, targets = [], []
    log = ["id,receiver,acquisition,clock_s,current_A,half_width_A"]
    for row in inputs.pop("records"):
        if row["split"] == "probe":
            targets.append(row)
        elif row["split"] != "system":
            low,high = row.pop("interval_A")
            log.append(f'{row["id"]},{row["receiver"]},run-{row["id"]},{row.pop("clock_s")},'
                       f'{(low+high)/2},{(high-low)/2}')
            del row["source"], row["kind"]
            plan.append(row)
    targets.extend(r for r in bench["records"] if r["split"]=="system")
    readings = dict(plan=plan,csv_text="\n".join(log),kind="synthetic",
                    source="synthetic current log",permission="redistributable example")
    inputs["records"] = [{"$result":["log",i]} for i in range(len(plan))]+targets
    return dict(steps=[dict(id="log",call="film_readings.ingest",arguments=readings),
                       dict(id="relay",call="space_relay.bench",arguments=route),
                       dict(id="lots",call="film_lots.solve",arguments=inputs)],
                outputs=dict(csv_sha256={"$result":["log",0,"csv_sha256"]},
                             relay={"$result":["relay","relay"]},lots={"$result":["lots"]}),
                spool_bytes=8000000,select_spool=True)


def campaign_example():
    """Route two distinct production zones to a calibrated common-mode detector."""
    import numpy as np
    from os_optics import builders as b
    from os_optics.contracts import ProjectSnapshot
    from os_optics.contracts.materials import PowerSeriesMaterial
    from . import film_campaign, space_feedback, space_paths
    from .space_guide import _pairs

    campaign = film_campaign.example()
    study = campaign["study"]
    waves = [600,603]
    glass = PowerSeriesMaterial(material_id="G",valid_wavelength_nm=(400,800),
                                coefficients=(1.44,),exponents=(-2,),absorption_coefficient_per_mm=0.)
    plate = b.window("plate",material="G",position=(.03,0,0),thickness_mm=.012,clear_radius_mm=.1)
    sensor = b.observation_plane("D",position=(.06,0,0),normal=(1,0,0))
    modes = _pairs(np.eye(2).reshape(2,1,1,2))
    channels = []
    for wave in waves:
        source = b.laser("A",wavelength_nm=wave,position=(0,0,0))
        project = ProjectSnapshot(components=(source,plate),observations=(sensor,),materials=(glass,))
        channels.append(dict(project=project.model_dump(mode="json",by_alias=True),source="A",
                             observation="D",pitch_nm=400,wavelength_nm=wave,launch=modes,collect=modes,
                             branches={"$result":["paths","rear"]},
                             routing=_pairs(np.vstack([.1*np.eye(2),.8*np.eye(2)]))))
    options = space_feedback.example()
    film = options.pop("film")
    del film["process"]
    film.update(patch_groups=study["exposures"]["part"]["patch_groups"],
                transient=dict(capacity_J_m3K=[1e6],frames=[
                    dict(steps=5,step_s=2e-13,power_scale=dict(left=1,right=1))]))
    film["patches"]["right"]["states"][0]["wavelength_nm"] = waves[1]
    options["ports"][1]["modes"] = [4,5]
    options["bench"] = {"$result":["plate"]}
    study["exposures"]["assembled"] = dict(film=film,feedback=options)
    study["models"]["D"] = dict(source="synthetic detector",dark_A=1e-7,observations=[],
        comb=dict(wavelengths_nm=waves,responsivity_A_W=[2.,.5],phase_rad=[0.,.8],
                  plane="shared",source="synthetic phase transfer"))
    study["meters"]["D"] = dict(clock_s=[0,200],offset_A=[[0,0]]*2,inverse_gain=[[1,1]]*2)
    study["records"].append(dict(id="assembled",split="system",lot="A",receiver="D",clock_s=180.,
        exposure="assembled",gate_s=[4e-13,1e-12],error_A=3e-6,interval_A=[0.,.002],
        detector=dict(plane="shared",analyzers=_pairs(np.array([[1,0],[1j,0]]))),
        source="synthetic design interval",kind="target"))
    return dict(steps=[
        dict(id="paths",call="space_paths.ghosts",arguments=dict(
            faces=[["plate","front"],["plate","back"]],max_reflections=2)),
        dict(id="plate",call="space_comb.bench",arguments=dict(channels=channels)),
        dict(id="study",call="film_campaign.solve",arguments=campaign)],
        outputs=dict(paths={"$result":["paths"]},channels={"$result":["plate","comb"]},
                     study={"$result":["study"]}),spool_bytes=5000000,select_spool=True)


def example(operation):
    """Build a runnable workflow for an installed API with a synthetic input."""
    if operation in ("resume_exposure_train","resume_transit","resume_motion","resume_sweep"):
        setup = example(operation[7:])["steps"][0]
        paused = dict(setup,id="pause",arguments=dict(setup["arguments"],stop_at=1))
        setup["arguments"]["resume"] = {"$result":["pause","checkpoint"]}
        return dict(steps=[paused,setup],outputs={"$result":["case"]},select_spool=True,spool_bytes=5000000)
    if operation == "adaptive_wafer":
        from .film_frozen import adaptive_example
        return adaptive_example(example("swept_wafer"))
    if operation == "window_chain":
        from .tetra_vector import wall_example
        args = wall_example()
        first = args["segments"][0]
        op = dict(id="window",call="tetra_vector.wall_operator",arguments=first.pop("sidewall"))
        first["operator"] = {"$result":["window"]}
        return dict(steps=[op,dict(id="case",call="tetra_vector.wall_chain",arguments=args)],
                    outputs={"$result":["case"]})
    if operation == "envelope_camera":
        from .space_inputs import envelope_example
        return dict(steps=[dict(id="case",call="space_envelope.solve",arguments=envelope_example())],
                    outputs={"$result":["case"]})
    if operation == "bridge_bias":
        from .tetra_bias import bridge_example
        return dict(steps=[dict(id="case",call="tetra_bias.expose",arguments=bridge_example())],
                    outputs={"$result":["case"]})
    if operation == "side_window":
        axes = [[i*length/n for i in range(n+1)] for length,n in ((750,6),(325,3),(450,4))]
        mesh = dict(axes_nm=axes,regions=[[["core"]*4 for _ in range(3)] for _ in range(6)])
        args = dict(mesh={"$result":["geometry"]},n={"core":1.5},frequency_Hz=200e12,
                    count=3,evanescent_count=3,incident_sqrt_W=[[1,0],[0,0]],
                    opening="xmax",radiation=dict(exterior_n=1.))
        return dict(steps=[dict(id="geometry",call="tetra_mesh.box",arguments=mesh),
                           dict(id="case",call="tetra_vector.sidewall",arguments=args)],
                    outputs={"$result":["case"]})
    if operation == "open_guide":
        lead = dict(rectangle=dict(width_nm=750,height_nm=325,cells_xy=[8,3]),
                    frequency_Hz=200e12,count=4,n=1.5)
        args = dict(sections=[lead,dict(lead,n=.8,evanescent_count=1)],lengths_nm=[211],
                    radiation=dict(exterior_n=1.2),incident_sqrt_W=[[1,0]])
        return dict(steps=[dict(id="case",call="tetra_vector.cascade",arguments=args)],
                    outputs={"$result":["case"]})
    if operation == "local_camera":
        from .space_inputs import local_example
        return dict(steps=[dict(id="case",call="space_spectrum.solve",arguments=local_example())],
                    outputs={"$result":["case"]})
    if operation == "loaded_bias":
        from .tetra_bias import loaded_example
        return dict(steps=[dict(id="case",call="tetra_bias.expose",arguments=loaded_example())],
                    outputs={"$result":["case"]})
    if operation == "event_camera":
        from .space_inputs import event_example
        return dict(steps=[dict(id="case",call="space_spectrum.solve",arguments=event_example())],
                    outputs={"$result":["case"]})
    if operation == "tetra":
        from . import tetra_device
        return tetra_device.example()
    physical = {"tetra_bias":("tetra_bias","tetra_bias.expose"),
                "supplier_band":("supplier_band","supplier_band.solve"),
                "supplier_fringe":("supplier_fringe","supplier_fringe.solve"),
                "supplier_area":("supplier_area","supplier_area.solve"),
                "tetra_clock":("tetra_clock","tetra_clock.simulate"),
                "tetra_vector":("tetra_vector","tetra_vector.modes"),
                "spectral_camera":("space_inputs","space_spectrum.solve"),
                "tetra_network":("tetra_network","tetra_network.solve"),
                "tetra_guide":("tetra_guide","tetra_guide.solve"),
                "heated_circuit":("patch_feedback","patch_feedback.solve"),
                "flowing_guide":("hybrid_flow","hybrid_flow.solve"),
                "coated_camera":("space_coated","space_coated.solve"),
                "modal_circuit":("patch_circuit","patch_circuit.solve"),
                "camera_ghosts":("space_cavity","space_cavity.solve"),
                "elastic":("hybrid_elastic","hybrid_elastic.solve"),
                "link":("patch_link","patch_link.solve"),
                "inertia":("hybrid_inertia","hybrid_inertia.solve"),
                "sensor_plate":("space_plate","space_plate.solve"),
                "flight":("patch_delay","patch_delay.solve"),
                "impact":("hybrid_impact","hybrid_impact.solve"),
                "pixel":("space_pixel","space_pixel.solve"),
                "external_return":("patch_return","patch_return.solve"),
                "carriage":("hybrid_dynamic","hybrid_dynamic.solve"),
                "beat":("space_beat","space_beat.solve"),
                "conjugate":("patch_conjugate","patch_conjugate.solve"),
                "track":("hybrid_track","hybrid_track.solve"),
                "shutter":("space_shutter","space_shutter.solve"),
                "moving_body":("patch_motion","patch_motion.solve"),
                "slide":("hybrid_slide","hybrid_slide.solve"),
                "imaging":("space_imaging","space_imaging.solve"),
                "finite_body":("patch_body","patch_body.solve"),
                "cooling":("hybrid_wedge","hybrid_wedge.solve"),
                "exposure_train":("space_exposure","space_exposure.solve"),
                "sweep":("space_sweep","space_sweep.solve"),
                "local_contact":("hybrid_local","hybrid_local.solve"),
                "bent_support":("patch_bend","patch_bend.solve"),
                "transit":("space_transit","space_transit.solve"),
                "contact":("hybrid_contact","hybrid_loop.solve"),
                "support_grid":("patch_support","patch_support.solve"),
                "motion":("space_motion","space_motion.solve"),
                "bonded":("hybrid_shared","hybrid_loop.solve"),
                "finite_beam":("patch_beam","patch_beam.solve"),
                "hot_beam":("patch_beam","patch_beam.steady"),
                "supported":("rcwa_patch_stack","rcwa_patch_stack.solve"),
                "hot_patch":("patch_thermal","patch_thermal.steady"),
                "mounted":("hybrid_leads","hybrid_loop.solve"),
                "zones":("space_network","space_network.solve")}
    if operation in physical:
        module,call = physical[operation]
        factory = import_module("."+module,__package__)
        args = factory.hot_example() if operation=="hot_beam" else factory.example()
        return dict(steps=[dict(id="case",call=call,arguments=args)],outputs={"$result":["case"]})
    if operation == "regroup":
        job = example("fiber")
        case = job["steps"][0]["arguments"]
        case.update(retain=[2,2],frequencies_Hz=["194e12","130e12"])
        job["steps"][1]["arguments"]["lines"] = [
            dict(frequency_Hz=f,incident=[[1.,0.]]+[[0.,0.]]*3) for f in case["frequencies_Hz"]]
        return job
    if operation == "dynamic":
        import numpy as np
        from os_optics import builders as b
        from os_optics.contracts import ProjectSnapshot
        from . import space_paths as sp, space_dynamic
        source = b.laser("A", wavelength_nm=600, position=(0, 0, 0))
        sensor = b.observation_plane("D", position=(.06, 0, 0), normal=(1, 0, 0))
        mask = b.beam_dump("X", position=(.024, 0, 0), axis=(1, 0, 0), radius_mm=.00029)
        scene = ProjectSnapshot(components=(source, mask), observations=(sensor,))
        project = scene.model_dump(mode="json", by_alias=True)
        project["components"][1]["surfaces"] = [dict(
            geometry="sag", origin_mm=[0, 0, 0], normal=[0, 0, 1], u_axis=[1, 0, 0],
            aperture=dict(shape="circle", radius_mm=.00029), curvature_per_mm=2000.,
            conic=-1., surface_id="dump", interaction=dict(kind="absorber"))]
        mode = np.zeros((1, 1, 5, 2), complex)
        mode[..., 0] = 1/np.sqrt(5)
        launch = sp._pairs(mode)
        channel = dict(source="A", observation="D", wavelength_nm=600, pitch_nm=200,
                       vector=True, angular_delays=True, max_delay_fields=4, mask_slices=4,
                       discovery=dict(max_hits=1, max_reflections=0, pixel_masks=True),
                       project=project, launch=launch, collect=launch,
                       routing=sp._pairs(np.array([[.4j], [.5]])))
        args = space_dynamic.example()
        args["bench"] = {"$result":["bench"]}
        hot = dict(args,thermal=dict(initial_K=300,bath_K=300,capacity_J_K=1e-14,
                                     conductance_W_K=.1,heat_fraction=.5),
                   frames=[dict(source=f["source"],end_s=f["end_s"]) for f in args["frames"]])
        return dict(steps=[dict(id="bench",call="space_comb.bench",arguments=dict(channels=[channel])),
                           dict(id="switched",call="space_dynamic.solve",arguments=args),
                           dict(id="thermal",call="space_dynamic.solve",arguments=hot)])
    if operation == "edges":
        base = dict(source="synthetic",wavelength_nm=600,period_nm=120,
                    layers=[dict(thickness_nm=40,segments=[[40,1],[80,[1.4,.03]]])],
                    angle_deg=25,azimuth_deg=35)
        steps = [dict(id="periodic",call="rcwa.conical",
                      arguments=dict(base,harmonics=[1,2],tolerance=1e-6))]
        gate = dict(ray=[0,0,-1],solid_angle_sr=.0002,distance_nm=300000,start_fs=999,duration_fs=19)
        beams = [dict(wavelength_nm=w,angle_deg=25,azimuth_deg=35,jones=[[.6,0],[0,.8]],
                      phase_rad=phase,irradiance_W_m2=1e6) for w,phase in [(600,0.),(611,.72)]]
        for count in (1,2,4):
            steps.append(dict(id="patch"+str(count),call="rcwa_patch.solve",
                              arguments=dict(base,periods=count,length_y_nm=80,pitch_nm=40,
                                             backend="fft" if count>3 else "dense")))
            args = steps[-1]["arguments"]
            steps.append(dict(id="red"+str(count),call="rcwa_patch.solve",
                              arguments=dict(args,wavelength_nm=611)))
            steps.append(dict(id="gate"+str(count),call="rcwa_patch.expose",
                              arguments=dict(responses=[{"$result":[s["id"]]} for s in steps[-2:]],
                                             beams=beams,detectors=[gate,dict(gate,start_fs=1035)])))
        return dict(steps=steps)
    if operation == "hot_fiber":
        from . import hybrid_fiber
        return dict(steps=[dict(id="fiber",call="hybrid_loop.solve",
                                arguments=hybrid_fiber.thermal_example())])
    if operation == "conical":
        case = dict(source="synthetic", period_nm=690, harmonics=[2,4], tolerance=1e-6,
                    layers=[dict(thickness_nm=80, segments=[[213,1.1],[477,[2.1,.06]]]),
                            dict(thickness_nm=49, segments=[[333,1.6],[357,1]])],
                    substrate_n=1.22, azimuth_deg=35)
        steps = []
        beams = []
        for j,(angle,wave,phase) in enumerate([(15,600,0.),(-21,600,.72),(17,605,-.83)]):
            steps.append(dict(id=f"line{j}",call="rcwa.conical",
                              arguments=dict(case,angle_deg=angle,wavelength_nm=wave)))
            beams.append(dict(response=j,normal_W_m2=1000*(j+1),phase_rad=phase,
                              jones=[[.6,0],[0,.8]]))
        gate = dict(side="T",center_nm=[31,-48],size_nm=[325,240],distance_nm=300,
                    start_fs=1.5,duration_fs=18,analyzer=[[.8,0],[0,-.6]])
        args = dict(responses=[{"$result":[s["id"]]} for s in steps],beams=beams,
                    windows=[gate,dict(gate,orders=[0]),dict(gate,side="R")])
        steps.append(dict(id="camera",call="rcwa_receiver.expose",arguments=args))
        return dict(steps=steps,outputs=dict(camera={"$result":["camera"]}),
                    spool_bytes=5000000, select_spool=True)
    if operation == "echo_meter":
        from copy import deepcopy
        job = example("balanced")
        paths, plate, source, meter = job["steps"]
        job["steps"] = [paths,plate]
        job["outputs"] = {}
        for n in (0,2):
            name = f"loop{n}"
            bench = {"$result":[name]}
            heat = deepcopy(source)
            heat["id"] = f"hot{n}"
            heat["arguments"]["bench"] = bench
            read = deepcopy(meter)
            read["id"] = f"meter{n}"
            read["arguments"].update(bench=bench, history={"$result":[heat["id"],"history"]},
                                     feedback_status={"$result":[heat["id"],"status"]})
            job["steps"].extend([dict(id=name,call="space_comb.echoes",arguments=dict(
                bench={"$result":["plate"]},max_returns=n,max_products=10000,
                loop_delays_s=[1e-14,2e-14])),heat,read])
            job["outputs"][name] = dict(readout={"$result":[read["id"]]},
                tails=[{"$result":[name,"comb",j,"omitted_gain_bound"]} for j in range(2)])
        return job
    if operation == "fiber":
        from . import hybrid_fiber
        case = hybrid_fiber.example()
        case["frequencies_Hz"].append("130e12")
        def first(key):
            return {"$result":["fiber","samples",0,key]}
        read = dict(report={"$result":["fiber"]},source="synthetic",
                    channels=first("channels"), reference_planes_nm=first("reference_planes_nm"),
                    phase={"$result":["fiber","phase"]},power_unit="W",
                    lines=[dict(frequency_Hz=f,incident=[[0,0]]*4+[[1,0]]+[[0,0]]*7)
                           for f in case["frequencies_Hz"]])
        return dict(steps=[dict(id="fiber",call="hybrid_fiber.solve",arguments=case),
                           dict(id="receiver",call="port_receiver.solve",arguments=read)])
    if operation == "assembly":
        from . import yee_assembly
        return dict(steps=[dict(id="pulse",call="yee_assembly.transient",
                                arguments=yee_assembly.example())])
    if operation == "ghost_error":
        from copy import deepcopy
        job = example("contacts")
        coarse = deepcopy(job["steps"][0])
        coarse["id"] = "direct"
        for channel in coarse["arguments"]["channels"]:
            channel["discovery"]["max_reflections"] = 0
        job["steps"].insert(1,coarse)
        spec = job["steps"][-1]["arguments"]["study"]
        spec["exposures"]["direct"] = deepcopy(spec["exposures"]["assembled"])
        spec["exposures"]["direct"]["feedback"]["bench"] = {"$result":["direct"]}
        spec["contrasts"] = {}
        for row in spec["records"][-2:]:
            key = row["id"]
            spec["records"].append(dict(row,id=key+"_direct",exposure="direct"))
            spec["contrasts"][key] = {key:1.,key+"_direct":-1.}
        job["outputs"]["direct"] = {"$result":["direct","comb"]}
        return job
    if operation == "swept_wafer":
        job = example("instrument_wafer")
        args = job["steps"][1]["arguments"]
        args.update(width_nm=[20,20],divisions=dict(A=1,B=1,common=1),units=args["units"][:1])
        args["schedule"].update(parallel=2,flexible=True)
        for name,lot in args["lots"].items():
            lot["blind"] = lot["blind"][:1]
            lot["candidates"] = [dict(lot["training"][0],id=name,cost=1,halfwidth=.01,
                time_s=6,duration_s=4,integrate_gain=True,scan_halfwidth_nm=.001,
                range_nm=[530,534],scan=[[0,531,0],[2,532,1],[4,533,2]])]
        return job
    if operation == "instrument_wafer":
        from .film_frozen import example as multi
        return multi(example("scheduled_wafer"))
    if operation == "scheduled_wafer":
        from .film_tensor_map import example as scheduled
        return scheduled(example("drift_wafer"))
    if operation == "drift_wafer":
        from .film_drift import example as drift_example
        return drift_example(example("wafer"))
    if operation == "wafer":
        from .film_area import wafer
        return wafer(example("contour_yield"))
    if operation == "contour_yield":
        from .film_area import contour
        return contour(example("area_yield"))
    if operation == "area_yield":
        from .film_area import example as area_example
        job = example("lot_yield")
        job["steps"][1]["arguments"] = area_example({"$result":["design","best"]})
        return job
    if operation == "lot_yield":
        from .film_yield import example as yield_example
        job = example("raw_lots")
        job["steps"][1].update(call="film_yield.solve",arguments=yield_example({"$result":["design","best"]}))
        return job
    if operation == "raw_lots":
        from .film_acquisition import example as raw_example
        design = example("mapped_batch")["steps"][0]
        args = raw_example({"$result":["design","best"]})
        return dict(steps=[design,dict(id="lots",call="film_acquisition.solve",arguments=args)],
                    outputs={"$result":["lots"]})
    if operation == "mapped_followup":
        job = example("mapped_probes")
        job["steps"].append(dict(id="updated",call="film_map.update",
            arguments=dict(training={"$result":["audit"]},design={"$result":["probes"]},
                           readings=dict(scan=.8965),source="synthetic follow-up",
                           permission="public example")))
        job["outputs"]["updated"] = {"$result":["updated"]}
        return job
    if operation == "mapped_probes":
        job = example("mapped_batch")
        audit = job["steps"][1]["arguments"]
        audit["training_only"] = True
        audit["observations"] = [r for r in audit["observations"] if r["role"]!="blind"]
        audit["positions_mm"]["witness"]["outer"] = [[12,0],[12,0]]
        base = dict(role="witness",plate="witness",spot=dict(outer=1.))
        candidates = [
            dict(base,id="inner",spot=dict(right=1.),channel="thickness_nm",
                 layers=[0,1],halfwidth=.1,cost=1),
            dict(base,id="outer",channel="thickness_nm",layers=[0,1],halfwidth=.1,cost=4),
            dict(base,id="scan",channel="T",polarization="p",angle_deg=30,
                 range_nm=[599.99,600.01],halfwidth=.001,cost=3)]
        job["steps"].append(dict(id="probes",call="film_map.probes",
            arguments=dict(training={"$result":["audit"]},candidates=candidates,
                           cost_unit="synthetic credits",budget=4,max_states=100)))
        job["outputs"]["probes"] = {"$result":["probes"]}
        return job
    if operation == "mapped_beam":
        job = example("mapped_batch")
        receivers = job["steps"][0]["arguments"]["products"]["part"]["receivers"]
        channels = {}
        for name,spec in receivers.items():
            beam = spec["bins"][0]
            bins = [dict(beam,id=site,site=site,incident_W=power,angle_deg=angle,
                         angle_range_deg=[angle-.01,angle+.01])
                    for site,power,angle in [("center",.0003,42),("edge",.0006,48),("rim",.0001,50)]]
            channels[name] = dict(bins=bins,limits_A=spec["limits_A"])
        job["steps"].append(dict(id="beam",call="film_map.forecast",
            arguments=dict(audit={"$result":["audit"]},plate="part",channels=channels,
                           source="synthetic registered cone")))
        job["outputs"]["beam"] = {"$result":["beam"]}
        return job
    if operation == "mapped_batch":
        from .film_map import example as map_example
        from .film_batch import receiver_example
        return dict(steps=[dict(id="design",call="film_batch.select",arguments=receiver_example()),
                           dict(id="audit",call="film_map.solve",
                                arguments=dict(map_example(),plan={"$result":["design","best"]}))],
                    outputs={k:{"$result":[k]} for k in ("design","audit")})
    if operation == "receiver_batch":
        from .film_batch import receiver_example
        job = example("witness_batch")
        job["steps"][0]["arguments"] = receiver_example()
        audit = job["steps"][1]["arguments"]
        for h in audit["hypotheses"].values():
            h["scale"]["H"] = h["scale"]["L"]
        audit["observations"][1].update(layers=[0,1],reading_nm=[119,122])
        audit["observations"][2].update(layers=[0,1,2],reading_nm=[181,183])
        return job
    if operation == "witness_batch":
        from .film_batch import selection_example
        readings = [dict(id="ref",role="standard",reference_nm=100,reading_nm=[99.9,100.1]),
                    dict(id="coupon",role="witness",plate="witness",layers=[0],reading_nm=[90,92]),
                    dict(id="finished",role="blind",plate="part",layers=[0,1],reading_nm=[151,152])]
        hypotheses = {k:dict(scale=dict(L=x),gain=g,offset_nm=0.)
                      for k,x,g in [("nominal",1.,1.),("slow",.99,1.),("fast",1.05,1.),("bias",1.,1.1)]}
        return dict(steps=[dict(id="design",call="film_batch.select",arguments=selection_example()),
                           dict(id="audit",call="film_batch.validate",
                                arguments=dict(plan={"$result":["design","best"]},hypotheses=hypotheses,
                                               source="synthetic gauge",kind="synthetic",observations=readings))],
                    outputs={k:{"$result":[k]} for k in ("design","audit")})
    if operation == "batch_coating":
        from .film_batch import example as batch_example
        return dict(steps=[dict(id="case",call="film_batch.solve",arguments=batch_example())],
                    outputs={"$result":["case"]})
    if operation in ("recipes","routes"):
        from .film_grid import recipe_example, route_example
        return dict(steps=[dict(id="case",call="film_grid.recipes",arguments=route_example() if operation=="routes" else recipe_example())],
                    outputs={"$result":["case"]})
    if operation == "clock_confidence":
        job = example("clock_log")
        job["steps"].append(dict(id="intervals",call="film_clocks.confidence",
            arguments=dict(replay={"$result":["counts"]},confidence_level=.95,
                           sampling="iid_planned_shots_fixed_rules")))
        job["outputs"] = {k:{"$result":[k]} for k in ("counts","intervals")}
        return job
    if operation == "clock_log":
        job = example("jitter")
        gates = ["assembled","late"]
        csv = "shot,gate,offset_s\n"
        for g,series in zip(gates,[[-1,0,-1,2,0,1],[0,2,-1,-1,0]]):
            csv += "".join(f"{i},{g},{v}e-14\n" for i,v in enumerate(series))
        job["steps"].insert(0,dict(id="log",call="film_clocks.ingest",
            arguments=dict(gates=gates,shots=list("012345"),csv_text=csv,
                           kind="synthetic",source="synthetic clock",permission="public example")))
        for r in job["steps"][-1]["arguments"]["records"]:
            if r["id"] in gates:
                r["jitter"] = {"$result":["log","laws",r["id"]]}
        job["steps"].append(dict(id="counts",call="film_clocks.replay",
            arguments=dict(report={"$result":["study"]},clocks={"$result":["log"]},
                           rules=[dict(weights=[1.,-1.],limits_C=[24e-18,26e-18])])))
        job["outputs"] = {"$result":["counts"]}
        return job
    if operation == "paired_clocks":
        job = example("multi_jitter")
        job["steps"][-1]["arguments"]["observations"] = [
            dict(gates=["assembled","late"],kind="synthetic",source="clock pair A",rho=[.4,.65]),
            dict(gates=["late","middle"],kind="synthetic",source="clock pair B",
                 lag_s=[0.,0.],probability=[.6,.8])]
        return job
    if operation == "multi_jitter":
        job = example("joint_jitter")
        rows = job["steps"][-2]["arguments"]["records"]
        from copy import deepcopy
        third = deepcopy(rows[0])
        third.update(id="middle",gate_s=[5e-13,9e-13])
        third["detector"]["contacts"]["minus"]["gate_s"] = [5.4e-13,9.4e-13]
        rows.append(third)
        job["steps"][-1]["arguments"].update(gates=["assembled","late","middle"],
            weights=[1.,-1.,0.],max_pairs=27,
            additional=[dict(weights=[1.,0.,-1.],limits_C=[7e-18,12e-18])])
        return job
    if operation == "joint_jitter":
        job = example("jitter")
        job["steps"].append(dict(id="paired",call="film_lots.joint_jitter",
            arguments=dict(report={"$result":["study"]},gates=["assembled","late"],
                           weights=[1.,-1.],limits_C=[24e-18,26e-18],max_pairs=9)))
        job["outputs"] = {"$result":["paired"]}
        return job
    if operation == "jitter":
        job = example("timing")
        for row in job["steps"][-1]["arguments"]["records"]:
            row["jitter"] = dict(source="synthetic clock histogram",
                offsets_s=[-1e-14,0.,2e-14],probabilities=[.4,.4,.2])
        return job
    if operation == "timing":
        job = example("contacts")
        step = job["steps"][-1]
        study = step["arguments"]["study"]
        lot = study["lots"]["A"]
        del lot["axes"]["mean"], lot["knots"]["mean"]
        model = study["models"]["D"]
        model["comb"]["contacts"]["minus"]["calibration"] = "diode"
        calibration = dict(references=study["calibration"]["references"],
            timing=dict(trigger=dict(delay_s=0., source="synthetic trigger"),
                        diode=dict(scale=1., tau_shift_s=0., source="synthetic RC standard")),
            axes=dict(jitter=[["timing","trigger","delay_s",2e-14]],
                      sensitivity=[["timing","diode","scale",.05],
                                   ["timing","diode","tau_shift_s",1e-14]]),
            knots=dict(jitter=[-1.,1.], sensitivity=[-1.,1.]))
        rows = study["records"][-2:]
        for row, start in zip(rows, (4e-13, 7e-13)):
            row.update(trigger="trigger",gate_s=[start,9e-13])
            row["detector"]["contacts"]["minus"]["gate_s"] = [start+4e-14,9.4e-13]
        for row, role in zip(rows[:], ("hot","blind")):
            rows.append(dict(row,id=role,split=role,kind="synthetic",exposure=role,
                             source="synthetic current interval",interval_A=[113e-6,115e-6] if role == "hot" else [130e-6,200e-6]))
        exposures = {k:study["exposures"]["assembled"] for k in ("hot","blind","assembled")}
        step.update(call="film_lots.solve", arguments=dict(lots=study["lots"], models=dict(D=model),
            calibration=calibration, records=rows, meters=dict(D=study["meters"]["D"]),
            exposures=exposures, max_cells=6))
        return job
    if operation == "contacts":
        job = example("drift")
        spec = job["steps"][-1]["arguments"]["study"]
        model = spec["models"]["D"]
        plus = dict(comb=model.pop("comb"), dark_A=model.pop("dark_A"))
        minus = dict(dark_A=2e-7, comb=dict(plus["comb"],
                     electronics=dict(tau_s=2e-13, initial_A=0.)))
        model["comb"] = dict(contacts=dict(plus=plus, minus=minus))
        for target in spec["records"][-2:]:
            # Two complementary polarization outputs, swapped on the second line.
            x = 2**-.5
            a = [[[x,0],[x,0]],[[0,x],[0,-x]]]
            b = [[[x,0],[-x,0]],[[0,-x],[0,-x]]]
            target["interval_A"] = [-.002,.002]
            target["detector"] = dict(plane="shared", contacts=dict(
                plus=dict(weight=1., analyzers=a),
                minus=dict(weight=-1., analyzers=b)))
        return job
    if operation == "drift":
        job = campaign_example()
        _,plate,study = job["steps"]
        job["steps"] = [plate,study]
        for channel in plate["arguments"]["channels"]:
            del channel["branches"]
            channel.update(discovery=dict(max_hits=7,max_reflections=2),
                           vector=True,pixel_delays=True)
        spec = study["arguments"]["study"]
        spec["models"]["D"]["comb"].update(transfers=[None,"lo"],
                electronics=dict(tau_s=1e-13,initial_A=2e-6))
        target = spec["records"][-1]
        spec["records"].append(dict(target,id="late",gate_s=[8e-13,1e-12]))
        del job["outputs"]["paths"]
        return job
    if operation == "balanced":
        job = campaign_example()
        study = job["steps"].pop()["arguments"]["study"]
        case = study["exposures"]["assembled"]
        film = dict(case["film"],**study["lots"]["A"]["center"])
        response = dict(wavelengths_nm=[600,603],A_W=[2.,.5],phase_rad=[0.,.8],
                        plane="shared",source="synthetic phase transfer")
        arm = dict(response=response,initial_A=2e-6,dark_A=1e-7,tau_s=1e-13,weight=1,
                   analyzers=study["records"][-1]["detector"]["analyzers"])
        other = dict(arm,weight=-1,tau_s=2e-13,
                     analyzers=[[[0,0],[1,0]],[[0,0],[0,1]]])
        standards = [dict(source="synthetic injection",input_A=x,reading_A=1.2*x+1e-6,
                          split="train" if i<3 else "held")
                     for i,x in enumerate([0.,.001,-.001,.0002])]
        job["steps"].extend([
            dict(id="hot",call="space_feedback.solve",arguments=dict(film=film,**case["feedback"])),
            dict(id="meter",call="comb_meter.detect",arguments=dict(
                feedback_status={"$result":["hot","status"]},
                history={"$result":["hot","history"]},bench={"$result":["plate"]},
                gates_s=[[4e-13,1e-12],[0,6e-13],[8e-13,1e-12]],
                contacts=dict(plus=arm,minus=other),
                calibration=dict(standards=standards,
                    covariance_A2=[[2e-14,1e-14,0],[1e-14,2e-14,0],[0,0,2e-14]])))])
        job["outputs"] = dict(paths={"$result":["paths"]},meter={"$result":["meter"]},
                              feedback={"$result":["hot","status"]})
        return job
    if operation == "hot":
        from . import film_array
        return dict(steps=[dict(id="design", call="film_array.design",
                                arguments=film_array.design_example())],
                    outputs={k:{"$result":["design",k]} for k in ("status","violations","hot")},
                    select_spool=True, spool_bytes=1000000)
    if operation == "instrument":
        from . import film_array
        from os_optics import builders as b
        from os_optics.contracts import ProjectSnapshot
        # The native laser supplies the pose only. A prescribed ideal relay
        # sends the two transmitted components into one pixel in local x,y.
        design = film_array.transient_example()
        patch = ["design","hot","reports","nominal","thermal","part","history"]
        wave = design["study"]["exposures"]["part"]["patches"]["left"]["states"][0]["wavelength_nm"]
        splitter = b.pbs("split", position=(.01,0,20), normal=(.8,.6,0))
        chief = (splitter.pose.to_pose().rotation.T @ [1.,0.,0.]).tolist()
        bench = ProjectSnapshot(components=(
            b.laser("input", wavelength_nm=wave, position=(0,0,20), direction=(1,0,0)),
            splitter), observations=tuple(
                b.observation_plane(k, position=(x,0,20), normal=(1,0,0))
                for k,x in (("front",.02),("rear",.03))))
        pixel = dict(pitch_nm=300, shape=[1,1])
        windows = [dict(pixel, anchor=["component","input"])] + [
            dict(pixel, anchor=["observation",k], local_axes=[[1,0,0],[0,-1,0],[0,0,-1]])
            for k in ("front","rear")]
        poses = dict(project=bench.model_dump(mode="json", by_alias=True), windows=windows,
                     wavelength_nm=wave, screens=[dict(pixel, anchor=["component","split"],
                     scattering="splitter", chief_local=chief)])
        steps = [dict(id="design", call="film_array.design", arguments=design),
                 dict(id="poses", call="space_field.register", arguments=poses)]
        outputs = dict(design={"$result":["design","status"]},
                       qualification={"$result":["design","hot","point_status"]},
                       violations={"$result":["design","violations"]},
                       fits={"$result":["design","hot","fits"]})
        for name,i in (("on",1), ("cool",2)):
            left = patch+[i,"patches","left"]
            sp = [{"$result":left+["fields",0,"outgoing",j]} for j in (2,3)]
            field = dict(wavelength_nm=wave, windows={"$result":["poses","windows"]},
                         screens={"$result":["poses","screens"]}, drive=[], iteration={},
                         illumination=[[[sp]], None, None])
            steps.append(dict(id=name, call="space_field.solve", arguments=field))
            outputs[name] = dict(time_s={"$result":patch+[i,"time_s"]},
                                 temperature_K={"$result":left+["temperature_K"]},
                                 transmitted_sqrt_W=sp, field={"$result":[name]})
        return dict(steps=steps, outputs=outputs, select_spool=True, spool_bytes=1000000)
    if operation == "splitter":
        from os_optics import builders as b
        from os_optics.contracts import ProjectSnapshot
        bench = ProjectSnapshot(components=(
            b.laser("input", wavelength_nm=1000, position=(0,0,20), direction=(1,0,0)),
            b.npbs("split", position=(.01,0,20), normal=(1,0,0))),
            observations=tuple(b.observation_plane(key, position=(x,0,20), normal=(1,0,0))
                               for key,x in (("near",.02), ("far",.03))))
        window = dict(pitch_nm=500, modes=[[[[[1,0],[0,0]]]]])
        windows = [dict(window, anchor=["component","input"])]
        for key in ("near","far"):
            windows.append(dict(window, anchor=["observation",key],
                                local_axes=[[1,0,0],[0,-1,0],[0,0,-1]]))
        poses = dict(project=bench.model_dump(mode="json", by_alias=True), windows=windows,
                     wavelength_nm=1000, screens=[dict(anchor=["component","split"],
                     shape=[1,1], pitch_nm=500, scattering="npbs")])
        field = dict(wavelength_nm=1000, windows={"$result":["poses","windows"]},
                     screens={"$result":["poses","screens"]}, drive=[[1,0],[0,0],[0,0]])
        return dict(steps=[dict(id="poses", call="space_field.register", arguments=poses),
                           dict(id="field", call="space_field.solve", arguments=field)],
                    outputs={"$result":["field"]}, select_spool=True, spool_bytes=1000000)
    if operation in ("tensor", "gate"):
        from . import yee_current
        job = yee_current.example()
        if operation == "gate":
            job.update(backend="fft", steps=18, gate=[6,17], contour_samples=64,
                       absorber=dict(vacuum_padding=19), rays=[[0,0,1],[1,0,0]],
                       drives=[dict(d, J_A_m2=d["J_A_m2"][10:28]) for d in job["drives"]])
        grid = {k:job[k] for k in ("shape","pitch_nm")}
        pitch = grid["pitch_nm"]
        materials, regions = {}, []
        for j, cell in enumerate(job["cells"]):
            name = f"material{j}"
            materials[name] = dict(source=job["source"], valid_nm=job["valid_nm"],
                                   **{k:v for k,v in cell.items() if k!="ijk"})
            regions.append(dict(kind="box", material=name, size_nm=[pitch]*3,
                                center_nm=[pitch*(i+.5) for i in cell["ijk"]]))
        for key in ("shape","pitch_nm","cells","valid_nm"):
            job[key] = {"$result":["solid",key]}
        outputs = dict(volume_nm3={"$result":["solid","volume_nm3"]},
                       lines={"$result":["read","lines"]})
        if operation == "gate":
            for k in ("contour","cell_dissipated_J","pulse_mass"):
                outputs[k] = {"$result":["read",k]}
        return dict(steps=[
            dict(id="solid", call="yee_geometry.tensors",
                 arguments=dict(grid, materials=materials, regions=regions)),
            dict(id="read", call="yee_current.solve", arguments=job)],
            outputs=outputs,
            select_spool=True, spool_bytes=1000000)
    if operation == "campaign":
        return campaign_example()
    if operation == "relay":
        return relay_example()
    if operation == "bench":
        from . import film_lots
        return dict(steps=[dict(id="lots",call="film_lots.solve",arguments=film_lots.bench_example())],
                    outputs={"$result":["lots"]})
    if operation == "stratified":
        from . import yee_stack
        case = yee_stack.example()
        windows = case.pop("windows")
        mixes = dict(diagonal=dict(x=[1,0],y=[1,0]), quadrature=dict(x=[1,0],y=[0,1]))
        return dict(steps=[
            dict(id="basis",call="yee_stack.freeze",arguments=case),
            dict(id="study",call="yee_stack.illuminate",
                 arguments=dict(bank={"$result":["basis"]},mixtures=mixes,windows=windows)),
            dict(id="port",call="yee_stack.project",arguments=dict(pitch_nm=case["pitch_nm"],
                 window={"$result":["study","windows",0,"quadrature"]},
                 ports=dict(linear={"$result":["study","windows",0,"diagonal","signal"]})))],
            outputs=dict(energy={"$result":["study","energy"]},port={"$result":["port"]}),
            spool_bytes=2000000,select_spool=True)
    if operation == "receiver":
        from . import yee_current
        case = yee_current.example()
        remote = {k:v for k,v in case.items()
                  if k not in ("planes","modes","incident","absorber","wavelengths_nm")}
        remote["wavelength_nm"] = 550
        plane = dict(axis="z", index=36, first=[-12,-10], shape=[29,25])
        return dict(spool_bytes=2000000, select_spool=True, steps=[
            dict(id="map", call="receiver_store.write",
                 arguments=dict(remote=remote, planes=[plane], tile_shape=[10,13])),
            dict(id="wide", call="receiver_store.detect", receiver="map", arguments=dict(plane=0)),
            dict(id="core", call="receiver_store.detect", receiver="map",
                 arguments=dict(plane=0, first=[-3,-4], shape=[10,11])),
            dict(id="port", call="receiver_store.project", receiver="map", template="map",
                 arguments=dict(plane=0, template_plane=0, channel="reference"))],
            outputs=[{"$result":[name]} for name in ("wide","core","port")])
    if operation == "coating":
        from . import solve as kernel
        design, batch = [page["example"] for page in kernel([
            dict(task="guide", model=m) for m in ("design", "coating_batch")])]
        design["export_cases"] = True
        batch["candidates"] = {"$result":["design", "products"]}
        return dict(steps=[dict(id="design", call="kernel.design", arguments=design),
                           dict(id="receiver", call="kernel.coating_batch", arguments=batch)],
                    outputs=dict(feasible={"$result":["design", "feasible"]},
                                 receiver={"$result":["receiver"]}),
                    select_spool=True, spool_bytes=1000000)
    if operation not in ("film_grid.solve", "film_feedback.screen", "space_field.solve", "yee_current.solve",
                         "supplier_phase.records"):
        raise ValueError("unknown workflow example")
    module = import_module("."+operation.split(".")[0], __package__)
    return dict(steps=[dict(id="case", call=operation, arguments=module.example())],
                outputs={"$result":["case"]})


if __name__ == "__main__":
    if sys.argv[1:] == ["--pulse-example"]:
        print(json.dumps(pulse_example()))
    elif sys.argv[1:] == ["--frequency-example"]:
        print(json.dumps(pulse_example(frequency=True)))
    elif sys.argv[1:2] == ["--example"]:
        print(json.dumps(example(sys.argv[2])))
    elif sys.argv[1:] == ["--list"]:
        print(json.dumps(catalog()))
    elif sys.argv[1:2] == ["--receivers"]:
        if len(sys.argv) != 3:
            raise ValueError("provide one JSON object mapping aliases to directories")
        print(json.dumps(bound(json.loads(sys.argv[2]),**json.load(sys.stdin)),allow_nan=False))
    elif sys.argv[1:] == ["--jsonl"]:
        for line, raw in enumerate(sys.stdin, 1):
            try:
                record = dict(line=line, ok=True, result=solve(**json.loads(raw)))
            except Exception as exc:
                record = dict(line=line, ok=False, error=type(exc).__name__, message=str(exc))
            print(json.dumps(record,allow_nan=False),flush=True)
    else:
        print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
