"""Open lattice reference for finite solids and mode-selective pulse studies."""
import cmath
import math

from . import open3d, yee_geometry, yee_modes
from .yee3d import MU, C


def _plane(receiver, key, axis, index, shape):
    import numpy as np
    j = "xyz".index(axis)
    uv = [(j+1)%3, (j+2)%3]
    fields = dict(axis=axis, index=index, basis=["xyz"[i] for i in uv])
    for name, units, scale in (("E","E_V_m",1.), ("Z0H","H_A_m",1/(MU*C))):
        a = np.asarray(receiver[key][name])[:,uv,:] * scale
        fields[units] = [a.transpose(1,0,2).reshape(2,shape[uv[0]],shape[uv[1]],2).tolist()]
    return fields


def lines(*, geometry, wavelengths_nm, axis, index, modes, incident,
          source, direction=(0,0,1), polarization=(1,0,0), nodes=24, rtol=.001,
          backend="dense", floor=0., fields=False):
    """Yield one wavelength at a time, with coarse/fine normalized modal readings."""
    if axis not in ("x","y","z") or type(index) is not int:
        raise ValueError("supply a plane axis and integer cell index")
    j = "xyz".index(axis)
    u,v = (j+1)%3,(j+2)%3
    shape, pitch = geometry["shape"], geometry["pitch_nm"]
    if shape[u]*shape[v] > 256:
        raise ValueError("open3d supports at most 256 probe cells")
    probes = []
    for a in range(shape[u]):
        for b in range(shape[v]):
            p = [index]*3
            p[u],p[v] = a,b
            probes.append(p)
    if not wavelengths_nm:
        raise ValueError("supply wavelengths")
    for w in wavelengths_nm:
        law = yee_geometry.spectrum(geometry=geometry, wavelengths_nm=[w])
        sample = law["lines"][0]
        row = dict(wavelength_nm=w, status=sample["status"], source=source,
                   valid_nm=law["valid_nm"], materials=law["materials"])
        if row["status"] != "computed":
            yield row
            continue
        if not .15 <= 2*math.pi*pitch/w <= 1:
            yield dict(row, status="outside_lattice_band")
            continue
        cells = []
        for p, pair in zip(law["ijk"],sample["epsilon_r"]):
            n = cmath.sqrt(complex(*pair))
            if n.real <= 0:
                break
            cells.append(dict(ijk=p, n=[n.real,n.imag]))
        if len(cells) != len(law["ijk"]):
            yield dict(row, status="unsupported_index")
            continue
        solved = open3d.solve(source=source, wavelength_nm=w, pitch_nm=pitch, cells=cells,
                              direction=direction, polarization=polarization, nodes=nodes,
                              rtol=rtol, probes=probes, backend=backend)
        row["status"] = solved["status"]
        if row["status"] == "missing_dependency":
            yield dict(row, package=solved["package"])
            continue
        request = dict(source=source, pitch_nm=pitch, direction=direction,
                       polarization=polarization, phase_step_rad=solved["phase_step_rad"],
                       origin_nm=[pitch/2]*3, axis=axis, index=index, shape=shape,
                       nodes=nodes, rtol=rtol, backend=backend)
        row.update(request=request, max_change=solved["max_change"],
                   receiver_change=solved["receiver_change"])
        for level in ("coarse","fine"):
            receiver = solved[level]["receiver"]
            readings = {}
            for key in ("incident","total"):
                maps = dict(request=request, wavelengths_nm=[w],
                            planes=[_plane(receiver,key,axis,index,shape)])
                readings[key] = yee_modes.receive(maps=maps, index=1., modes=modes, phasor=True)
                if fields and level == "fine":
                    row[key] = maps
            normalized = yee_modes.transfer(signal=readings["total"], reference=readings["incident"],
                                            incident=incident, floor=floor)
            row[level] = normalized["lines"][0]
        yield row


def solve(*, pulse=None, **kwargs):
    """Compare already normalized amplitudes, without equating boundary conditions."""
    refs = {}
    if pulse is not None:
        if pulse["unit"] != "J/Hz" or pulse["incident"] != kwargs["incident"]:
            raise ValueError("supply normalized pulse data with the same incident name")
        refs = {r["wavelength_nm"]:r for r in pulse["lines"]}
        if len(refs) != len(pulse["lines"]):
            raise ValueError("duplicate pulse lines")
    result = []
    for row in lines(**kwargs):
        result.append(row)
        if pulse is None or "fine" not in row:
            continue
        ref = refs.get(row["wavelength_nm"])
        fine = row["fine"]
        reason = ("missing" if ref is None else ref["unresolved"] or fine["unresolved"])
        delta = {}
        if reason is None:
            for name in sorted(ref["channels"].keys() | fine["channels"].keys()):
                if name not in ref["channels"] or name not in fine["channels"]:
                    delta[name] = None
                    continue
                z = (complex(*ref["channels"][name]["amplitude"])
                     - complex(*fine["channels"][name]["amplitude"]))
                delta[name] = [z.real,z.imag]
        row.update(pulse_unresolved=reason, pulse_minus_open=delta)
    return dict(lines=result, pulse=pulse, incident=kwargs["incident"])
