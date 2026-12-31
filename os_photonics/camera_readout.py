"""Read a saved deformed detector flux map with independently supplied observations."""
from math import fsum
import json
import sys

from .aperture_camera import _compare
from .finite_aperture import _number, _pair
from .screen_power import _response


def extract(result, *, source):
    """Condense a trusted return_surface or converged steady result for offline scoring."""
    if "history" in result:
        if result["status"] != "converged":
            raise ValueError("thermal equilibrium unresolved")
        result = result["optical"]
    if result["status"] != "propagated":
        raise ValueError("missing displaced quadrature")
    reference = result["reference"]
    wavelengths = {mode["id"]: mode["wavelength_nm"] for mode in reference["modes"]}
    if set(wavelengths) != {mode["id"] for mode in result["modes"]}:
        raise ValueError("incomplete displaced modes")
    return dict(source=source, geometry=reference["geometry"],
                samples_per_axis=result["reference_heat"]["footprint_shape"][2],
                modes=[dict(id=m["id"], wavelength_nm=wavelengths[m["id"]], signed_W=m["signed_W"])
                       for m in result["modes"]])


def solve(*, source, geometry, samples_per_axis, modes, calibration, observations, criterion,
          response=None):
    """Map moved powers to original material pixel IDs at fixed electrical responsivity."""
    shape = geometry["shape"]
    if (not isinstance(source,str) or not source.strip() or not _pair(shape) or
            any(type(n) is not int or n<1 for n in [*shape,samples_per_axis])
            or not isinstance(modes,list) or not modes or not isinstance(criterion,dict)):
        raise ValueError("declare flux source, shape, subgrid count, modes and criterion")
    rows,cols = shape
    size = samples_per_axis**2
    gains = _response(calibration,response)
    records, missing, ids = [],[],set()
    for m in modes:
        name, wave, values = m["id"], m["wavelength_nm"], m["signed_W"]
        if (not isinstance(name,str) or not name.strip() or name in ids or not _number(wave)
                or wave<=0 or not isinstance(values,list) or len(values)!=rows*cols*size
                or not all(map(_number,values))):
            raise ValueError("each distinct mode needs a wavelength and one signed W per subcell")
        ids.add(name)
        gain = gains.get(wave)
        if gain is None:
            missing.append(name)
        records.append(dict(id=name,wavelength_nm=wave,relative_DN_per_W=gain))
    signed, equivalent, negative = [], [], []
    for j in range(rows):
        signed.append([])
        equivalent.append([])
        for i in range(cols):
            start = (j*cols+i)*size
            groups = [m["signed_W"][start:start+size] for m in modes]
            back = [r["id"] for r,g in zip(records,groups)
                    if r["relative_DN_per_W"]!=0 and min(g)<0]
            if back:
                negative.append(dict(row=j,column=i,modes=back))
            signed[j].append(fsum(map(fsum,groups)))
            equivalent[j].append(None if missing or back else
                                 fsum(r["relative_DN_per_W"]*fsum(g) for r,g in zip(records,groups)))
    result = dict(source=source, status="partial" if missing or negative else "covered",
                  geometry=geometry, modes=records, missing_modes=missing, backflow=negative,
                  signed_pixel_W=signed, signed_active_W=fsum(map(fsum,signed)),
                  equivalent_pixel_W=equivalent, response=response, samples_per_axis=samples_per_axis)
    return _compare(result,calibration,observations,criterion)


if __name__ == "__main__":
    print(json.dumps(solve(**json.load(sys.stdin)),allow_nan=False))
