"""Transfer a sampled stack to OS Optics LC, then import full reflected Jones fields."""
import dataclasses
import json

from . import solve


def mirror(*, wavelength_nm, layers, substrate_n, incident_n=1):
    """Build a native Mirror at one wavelength. Return its independent normal-incidence check."""
    import os_optics_lc as lc

    if not isinstance(layers, list) or any(
            not isinstance(layer, dict) or set(layer) != {"n", "thickness_nm"} for layer in layers):
        raise ValueError("supply n and thickness_nm for each isotropic layer")
    request = dict(task="film", polarization="s", wavelength_nm=wavelength_nm, angle_deg=0,
                   layers=layers, substrate_n=substrate_n, incident_n=incident_n)
    result = solve(request)["result"]
    indices = result["indices"]
    native = lc.Mirror(
        layers=tuple(lc.Layer(index=n, extinction=k, thickness_um=layer["thickness_nm"]/1000)
                     for (n, k), layer in zip(indices[1:-1], layers)),
        substrate_index=indices[-1][0], substrate_extinction=indices[-1][1],
        wavelength_nm=wavelength_nm)
    r = native.reflection_coefficient(wavelength_nm, indices[0][0])
    return native, dict(request=request, film_r=result["r"], lc_r=[float(r.real), float(r.imag)],
                        absolute_difference=float(abs(r-complex(*result["r"]))))


def _pairs(a):
    import numpy as np
    return np.stack((a.real, a.imag), axis=-1).tolist()


def pack(table, *, source):
    """Freeze a native LookupTable for absolute-phase reflection at one angle."""
    import numpy as np
    from os_optics_lc import LookupTable

    if not isinstance(source, str) or not source.strip():
        raise ValueError("supply a source note")
    if not isinstance(table, LookupTable):
        raise ValueError("need a native LookupTable")
    sampling = dict(table.sampling)
    if (sampling["normalization"] != "ideal mirror (perfect conductor) at the reference plane = identity"
            or sampling["phase_convention"] != "exp(-i omega t); field multiplied by exp(+i phase)"):
        raise ValueError("unknown phase reference")
    sampling["cell"] = dataclasses.asdict(sampling["cell"])
    record = dict(schema="os-photonics/lc-reflection/1", source=source, sampling=sampling,
                  wavelength_nm=table.wavelength_nm, levels=table.levels.tolist(),
                  voltages_v=table.voltages_v.tolist(),
                  # A PEC at the face has tangential electric reflection -I.
                  reflection_xy=_pairs(-table.jones))
    if table.incident.polar_deg:
        record.update(schema="os-photonics/lc-reflection/2",
                      polar_deg=table.incident.polar_deg,azimuth_deg=table.incident.azimuth_deg)

    def convert(value):
        if isinstance(value, (np.generic, np.ndarray)):
            return value.tolist()
        raise TypeError(f"unexpected sampling metadata {type(value)}")

    return json.loads(json.dumps(record, allow_nan=False, default=convert))


def outgoing(record, *, pattern, incident_xy, dx_nm, dy_nm, z_nm=0):
    """Apply a saved local Jones array and make a waves request in the outward frame."""
    import numpy as np

    extra = {}
    if record.get("schema") == "os-photonics/lc-reflection/2":
        theta,phi = np.radians([record["polar_deg"],record["azimuth_deg"]])
        if not (0<theta<np.pi/2 and np.isfinite(phi)):
            raise ValueError("expected oblique incidence from +Z")
        extra["carrier_uv"] = [float(np.sin(theta)*v) for v in (np.cos(phi),np.sin(phi))]
    elif record.get("schema") != "os-photonics/lc-reflection/1":
        raise ValueError("unknown LC reflection format")
    if any(type(level) is bool for level in np.asarray(pattern, dtype=object).flat):
        raise ValueError("boolean drive levels are unsupported")
    pattern = np.asarray(pattern)
    levels = np.asarray(record["levels"])
    matrix = np.asarray(record["reflection_xy"])
    if (pattern.ndim != 2 or pattern.size == 0 or pattern.dtype.kind not in "iu"
            or levels.ndim != 1 or levels.dtype.kind not in "iu" or len(set(levels)) != levels.size
            or not np.isin(pattern, levels).all()):
        raise ValueError("supply a rectangular grid of available integer levels")
    if (matrix.shape != (levels.size, 2, 2, 2) or matrix.dtype.kind not in "fiu"
            or not np.isfinite(matrix).all()):
        raise ValueError("expected two by two complex matrices")
    field = np.asarray(incident_xy, dtype=complex)
    if field.shape not in ((2,), pattern.shape+(2,)) or not np.isfinite(field).all():
        raise ValueError("expected a uniform or per-pixel complex vector (Ex,Ey)")
    n = record["sampling"]["incident_index"]
    wave = record["wavelength_nm"]
    if not all(type(x) in (float, int) and np.isfinite(x) and x > 0 for x in (dx_nm, dy_nm, wave, n)):
        raise ValueError("positive pitch, wavelength and medium index required")
    if type(z_nm) not in (int, float) or not np.isfinite(z_nm) or z_nm < 0:
        raise ValueError("nonnegative outgoing distance required")
    order = np.argsort(levels)
    rows = order[np.searchsorted(levels[order], pattern)]
    reflected = np.einsum("...ij,...j->...i", (matrix[..., 0]+1j*matrix[..., 1])[rows], field)
    return dict(task="waves", n=n, wavelength_nm=wave, dx_nm=dx_nm, dy_nm=dy_nm, z_nm=z_nm,
                ex=_pairs(reflected[..., 0]), ey=_pairs(reflected[..., 1]), **extra)


def subpixel(native, *, source, incident_xy, shape, z_nm=0):
    """Integrate native piecewise-constant subpixel envelopes over active rectangles."""
    import numpy as np
    from os_optics_lc import SubpixelField

    if not isinstance(native,SubpixelField):
        raise ValueError("expected native SubpixelField")
    h,w = shape
    if any(type(n) is not int or not 1<=n<=128 for n in (h,w)):
        raise ValueError("supply output shape [rows,columns] with 1..128 samples per axis")
    record = pack(native.table,source=source)
    rows,cols = native.levels.shape
    px,py = (v*1e6 for v in native.pitch_mm)
    lx,ly = px*cols,py*rows
    job = outgoing(record,pattern=native.table.levels[native.index],
                   incident_xy=incident_xy,dx_nm=lx/w,dy_nm=ly/h,z_nm=z_nm)

    # Native rows run toward -Y. Use physical centres, keeping the
    # device centre as (0,0) and the first waves sample there.
    def integral(count,centres,period):
        m = np.fft.fftfreq(count)*count
        width = np.sqrt(native.fill_factor)/len(centres)
        weights = width*np.sinc(m*width)
        return weights[:,None]*np.exp(-2j*np.pi*np.outer(m,centres*1e6/period))

    X,Y = integral(w,native.x_mm,lx),integral(h,native.y_mm,ly)
    total = kept = 0.
    for name in ("ex","ey"):
        field = np.asarray(job[name]) @ [1.,1j]
        coeff = Y @ field @ X.T
        job[name] = _pairs(np.fft.ifft2(coeff,norm="forward"))
        total += float(native.fill_factor*np.mean(abs(field)**2))
        kept += float(np.sum(abs(coeff)**2))
    return dict(source=source,scope=native.scope,pattern=native.levels.tolist(),
                index=native.index.tolist(),table=record,oversampling=list(native.oversampling),
                fill_factor=native.fill_factor,pitch_nm=[px,py],fringing_um=native.fringing_um,
                transverse_mean_square=total,retained_mean_square=kept,
                omitted_fraction=None if not total else 1-kept/total,request=job)


def _planes(document, *, source, pitch_mm, fill_factor, normal_incidence):
    """Normalize all native beam-weighted components by one delivered power."""
    import numpy as np
    from .finite_aperture import _number, _pair

    settings = document["settings"]
    if (document["analysis"]!="MODULATOR_FIELD" or not document["execution"]["complete"]
            or settings["request"]["output"]["kind"]!="DEVICE_PLANE"
            or settings["power_normalization"]["absolute"]!="KNOWN"
            or type(normal_incidence) is not bool or not isinstance(source,str) or not source.strip()
            or not _pair(pitch_mm) or min(pitch_mm)<=0
            or not _number(fill_factor) or not 0<fill_factor<=1):
        raise ValueError("require a complete polarized device plane and calibrated active geometry")
    watts, = [q["value"] for q in document["quantities"] if q["quantity_id"]=="delivered_power_W"
              and q["state"]=="KNOWN" and q["unit"]=="W"]
    data = document["arrays"]["device_plane"]
    x,y = [np.asarray(data[k],float) for k in ("x_mm","y_mm")]
    dx,dy = pitch_mm
    if (not {"field_a","field_x","field_y"}<=data.keys() or "subpixel_aa" in data or
            any(axis.ndim!=1 or not axis.size or not np.isfinite(axis).all() or
                not np.allclose(np.diff(axis),pitch,rtol=1e-6,atol=1e-12)
                for axis,pitch in ((x,dx),(y,-dy)))):
        raise ValueError("expected LCOS pixel centres in native row order")

    def component(key):
        raw = data[key]
        re,im = [np.asarray(raw[k],float) for k in ("re","im")]
        if re.ndim!=3 or not len(re) or re.shape[1:]!=(len(y),len(x)) or im.shape!=re.shape:
            raise ValueError("require polarized sources at pixel resolution")
        return (re+1j*im)[:,::-1]

    ex,ey = component("field_x"),component("field_y")
    if ex.shape!=ey.shape:
        raise ValueError("mismatched polarization arrays")
    summary = document["arrays"].get("summary",{})
    beams = summary.get("beams",[])
    directions = [b["directions"]["specular"] for b in beams]
    if normal_incidence:
        if any(abs(d[0])+abs(d[1])>1e-10 for d in directions):
            raise ValueError("oblique native beam requires normal_incidence=False")
        directions = [[0.,0.,1.]]*len(ex)
    if (len(directions)!=len(ex) or any(len(d)!=3 or not all(map(_number,d))
            or d[2]<=0 or np.hypot(*d[:2])>=1 or abs(np.linalg.norm(d)-1)>1e-9
            for d in directions)):
        raise ValueError("require one forward specular unit vector per native field")
    # Native field components carry the beam weights. Their transverse
    # norm includes Ez. Convert from projected area to normal flux once.
    u,v,w = np.array(directions)[:,:,None,None].transpose(1,0,2,3)
    ez = -(ex*u+ey*v)/w
    integral = float(np.sum(abs(ex)**2+abs(ey)**2+abs(ez)**2)*dx*dy*fill_factor)
    ex,ey = ex/np.sqrt(w),ey/np.sqrt(w)
    if not _number(watts) or watts<=0 or not 0<integral<float("inf"):
        raise ValueError("need positive known delivered power and nonzero finite field")
    # Normalize the rectangle approximation in vacuum by the plane-wave impedance.
    unit = (2*376.730313*watts*1e6/integral)**.5
    plane = dict(field_unit_v_m=unit,
                 wavelength_nm=settings["wavelength_nm"],dx_nm=dx*1e6,dy_nm=dy*1e6,
                 active_nm=[p*1e6*fill_factor**.5 for p in pitch_mm])
    frame = dict(origin_nm=[float(x[0])*1e6,float(y[-1])*1e6,0],u=[1,0,0],v=[0,1,0])
    return dict(identity=document["identity"],issues=document["issues"],delivered_W=watts,
                sampled_relative_power=integral,fill_factor=fill_factor,
                directions=directions,
                emitters=[dict(source=source,plane=dict(plane,ex=_pairs(a),ey=_pairs(b),
                               **({} if normal_incidence else dict(carrier_uv=d[:2]))),frame=frame)
                          for a,b,d in zip(ex,ey,directions)])


def device_plane(document, *, source, pitch_mm, fill_factor, normal_incidence):
    """Convert a single polarized OS Optics LCOS DEVICE_PLANE to finite emitting rectangles."""
    report = _planes(document,source=source,pitch_mm=pitch_mm,fill_factor=fill_factor,
                     normal_incidence=normal_incidence)
    emitter, = report.pop("emitters")
    return dict(report,emitter=emitter)


def device_modes(document, *, source, pitch_mm, fill_factor, normal_incidence, steps):
    """Preserve the native incoherent beam axis for aperture_camera and camera_heat."""
    from copy import deepcopy
    if not isinstance(steps,list) or not steps:
        raise ValueError("supply a finite path to the camera")
    report = _planes(document,source=source,pitch_mm=pitch_mm,fill_factor=fill_factor,
                     normal_incidence=normal_incidence)
    modes = [dict(id=f"beam-{i}",path=deepcopy(dict(emitter,steps=steps)))
             for i,emitter in enumerate(report.pop("emitters"))]
    return dict(report,modes=modes)


def angular_modes(document, *, cell, drive, rerun, source, pitch_mm, fill_factor, steps):
    """Regenerate one angle-specific native model and single-beam project per beam."""
    from math import atan2, degrees, hypot, fsum
    import numpy as np
    from os_optics_lc.engine import to_modulator_model

    options = dict(source=source,pitch_mm=pitch_mm,fill_factor=fill_factor,normal_incidence=False)
    baseline = _planes(document,**options)
    if cell.incident_index!=1:
        raise ValueError("device plane assumes vacuum")
    wave = document["settings"]["wavelength_nm"]
    grid = document["arrays"]["device_plane"]
    size = len(grid["x_mm"]),len(grid["y_mm"])
    beams = document["arrays"]["summary"]["beams"]
    labels = [b["label"] for b in beams]
    if len(set(labels))!=len(labels):
        raise ValueError("need distinct beam labels")
    modes,records = [],[]
    for label,d in zip(labels,baseline["directions"]):
        x,y,z = d
        theta = degrees(atan2(hypot(x,y),z))
        phi = degrees(atan2(y,x))%360 if theta else 0.
        model = to_modulator_model(cell,drive,[wave],pixel_count=size,pitch_mm=tuple(pitch_mm),
                                   fill_factor=fill_factor,method="berreman",coupling="include",
                                   polar_deg=theta,azimuth_deg=phi)
        single = rerun(label,model)
        receipt = device_modes(single,steps=steps,**options)
        beam, = single["arrays"]["summary"]["beams"]
        plane = single["arrays"]["device_plane"]
        if (beam["label"]!=label or single["settings"]["wavelength_nm"]!=wave
                or any(not np.array_equal(plane[key],grid[key]) for key in ("x_mm","y_mm"))
                or not np.allclose(receipt["directions"][0],d,atol=1e-10,rtol=0)):
            raise ValueError("single-beam project changed label, wavelength, grid or direction")
        mode, = receipt.pop("modes")
        modes.append(dict(mode,id=label))
        records.append(dict(receipt,label=label,polar_deg=theta,azimuth_deg=phi,model=model))
    return dict(source=source,identity=baseline["identity"],issues=baseline["issues"],
                delivered_W=fsum(r["delivered_W"] for r in records),beams=records,modes=modes)


def beam_spectrum(*,cell,drive,source,wavelength_nm,pattern,incident_xy,dx_nm,dy_nm,
                  max_omitted_fraction,z_nm=0,carrier_uv=(0.,0.)):
    """Apply one native Berreman table per propagating incident spatial frequency."""
    import numpy as np
    import os_optics_lc as lc
    from .finite_aperture import _number

    shape = np.asarray(pattern).shape
    field = np.asarray(incident_xy,complex)
    carrier = np.asarray(carrier_uv)
    if (len(shape)!=2 or not all(shape) or field.shape!=shape+(2,) or not np.isfinite(field).all()
            or carrier.shape!=(2,) or carrier.dtype.kind not in "iuf" or not np.isfinite(carrier).all()
            or np.linalg.norm(carrier)>=1 or not _number(max_omitted_fraction)
            or not 0<=max_omitted_fraction<1
            or not all(_number(v) and v>0 for v in (dx_nm,dy_nm,wavelength_nm))):
        raise ValueError("supply finite complex xy envelope, forward carrier and omission budget")
    ny,nx = shape
    spectrum = np.fft.fft2(field,axes=(0,1))/(nx*ny)
    norm = np.linalg.norm(spectrum)
    if not 0<norm<float("inf"):
        raise ValueError("require a nonzero finite input norm")
    wave = wavelength_nm/cell.incident_index
    fx,fy = np.fft.fftfreq(nx),np.fft.fftfreq(ny)
    u,v = np.meshgrid(carrier[0]+fx*wave/dx_nm,carrier[1]+fy*wave/dy_nm)
    propagating = np.hypot(u,v)<1
    omitted = float(np.linalg.norm(spectrum[~propagating])/norm)
    if omitted>max_omitted_fraction or not np.any(spectrum[propagating]):
        return dict(status="unresolved",omitted_fraction=omitted,request=None)
    out = np.zeros_like(field)
    records = []
    for j,i in np.argwhere(propagating & np.any(spectrum!=0,axis=2)):
        theta = float(np.degrees(np.arcsin(np.hypot(u[j,i],v[j,i]))))
        phi = float(np.degrees(np.arctan2(v[j,i],u[j,i]))) if theta else 0.
        incident = lc.Incident(jones=(1.,0.),polar_deg=theta,azimuth_deg=phi)
        table = lc.lookup_table(cell,drive,wavelength_nm,levels=np.unique(pattern),
                                incident=incident,method="berreman")
        record = pack(table,source=source)
        job = outgoing(record,pattern=pattern,incident_xy=spectrum[j,i],
                       dx_nm=dx_nm,dy_nm=dy_nm,z_nm=z_nm)
        local = np.stack([np.asarray(job[key]) @ [1.,1j] for key in ("ex","ey")],axis=2)
        phase = np.exp(2j*np.pi*(np.arange(nx)*fx[i]+np.arange(ny)[:,None]*fy[j]))
        out += local*phase[...,None]
        records.append(dict(bin_yx=[int(j),int(i)],incident_xy=_pairs(spectrum[j,i]),table=record))
    job.pop("carrier_uv",None)
    if np.any(carrier):
        job["carrier_uv"] = carrier.tolist()
    job.update(ex=_pairs(out[...,0]),ey=_pairs(out[...,1]))
    return dict(status="computed",omitted_fraction=omitted,bins=records,request=job)


def finite_beam(*, cell, drive, source, wavelength_nm, pattern, incident_xy, dx_nm, dy_nm,
                max_omitted_fraction, windows_yx, field_unit_v_m, origin_nm, gap_nm,
                active_nm, subcells, detector, tolerance_W, carrier_uv=(0.,0.)):
    """Compare two incident FFT windows at a nonperiodic vector receiver."""
    import numpy as np
    from .finite_aperture import _integrate, _sources, _number, _pair

    levels = np.asarray(pattern)
    field = np.asarray(incident_xy,complex)
    if (levels.ndim!=2 or not levels.size or field.shape!=levels.shape+(2,)
            or len(windows_yx)!=2 or any(len(w)!=2 for w in windows_yx)
            or any(type(k)!=int or k<m for w in windows_yx for k,m in zip(w,levels.shape))
            or any(b<a for a,b in zip(*windows_yx)) or tuple(windows_yx[0])==tuple(windows_yx[1])
            or type(subcells)!=int or subcells<=0 or not _pair(origin_nm)
            or not _number(tolerance_W) or tolerance_W<0 or not _number(field_unit_v_m)
            or field_unit_v_m<=0 or not _pair(active_nm)
            or any(not 0<a<=p for a,p in zip(active_nm,(dx_nm,dy_nm)))):
        raise ValueError("expected two increasing windows covering the field and finite active pixels")
    records = []
    for window in windows_yx:
        pad = [(0,k-m) for k,m in zip(window,levels.shape)]
        result = beam_spectrum(cell=cell,drive=drive,source=source,wavelength_nm=wavelength_nm,
                               pattern=np.pad(levels,pad,mode="edge"),
                               incident_xy=np.pad(field,pad+[(0,0)]),dx_nm=dx_nm,dy_nm=dy_nm,
                               carrier_uv=carrier_uv,max_omitted_fraction=max_omitted_fraction)
        record = dict(window_yx=window,omitted_fraction=result["omitted_fraction"])
        records.append(record)
        if result["request"] is None:
            continue
        # Combine equivalent emitters before diffraction, keeping each bin's
        # physical phase even within the active rectangle of one pixel.
        emitters = {}
        for item in result["bins"]:
            drive_xy = np.array(item["incident_xy"])@[1,1j]
            plane = outgoing(item["table"],pattern=pattern,incident_xy=drive_xy,dx_nm=dx_nm,dy_nm=dy_nm)
            del plane["task"],plane["z_nm"]
            plane.update(active_nm=active_nm,field_unit_v_m=field_unit_v_m)
            u,v = plane.get("carrier_uv",(0.,0.))
            k = 2*np.pi*plane["n"]/wavelength_nm
            x,y = np.meshgrid(np.arange(levels.shape[1])*dx_nm,np.arange(levels.shape[0])*dy_nm)
            phase = np.exp(1j*k*(u*x+v*y))
            for key in ("ex","ey"):
                plane[key] = _pairs(phase*(np.asarray(plane[key])@[1,1j]))
            for a,b,ex,ey in _sources(plane,subcells,origin_nm):
                ax,ay = emitters.get((a,b),(0j,0j))
                emitters[a,b] = ax+ex,ay+ey
        response = _integrate(source=source,plane=plane,origin_nm=origin_nm,
                              target_origin_nm=detector["center_nm"],shape=[1,1],
                              dx_nm=dx_nm,dy_nm=dy_nm,gap_nm=gap_nm,subcells=subcells,
                              input_z_nm=0,detector=detector,
                              emitters=[(*xy,*e) for xy,e in emitters.items()])
        record.update(bins=result["bins"],detector=response["detector"])
    report = dict(source=source,windows=records,tolerance_W=tolerance_W,status="unresolved")
    if all("detector" in r for r in records):
        a,b = [r["detector"] for r in records]
        delta = np.array(b["pixel_W"])-a["pixel_W"]
        report["window_change_W"] = delta.tolist()
        if max(np.max(abs(np.array(x))) for x in (delta,a["pixel_change_W"],b["pixel_change_W"]))<=tolerance_W:
            report["status"] = "within_tolerance"
    return report
