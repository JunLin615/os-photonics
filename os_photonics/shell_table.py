"""Export circular-pair series, read without scientific Python dependencies."""
import cmath
import json
import math
import sys


def export(*, series, source, contrasts, nominal):
    """Reduce exterior VSH terms and recoil integrals for a fixed circular pair."""
    import numpy as np
    from .vector_shell import _angular

    if (not isinstance(source, str) or not source.strip() or not math.isfinite(nominal)
            or nominal <= 0 or not contrasts or not all(math.isfinite(v) for v in contrasts)):
        raise ValueError("supply provenance, a positive reference contrast and allowed contrasts")
    order = series["order"]
    rays, w, l, m, _, _, T, _ = _angular(order, series["polar"], series["azimuth"])
    B = series["boundaries"]
    far = series["far"]
    scale = series["irradiance_W_m2"]*1e-18
    k = 2*math.pi/series["wavelength_nm"]

    def extinction(drive):
        # Symmetric incident/scattered interference, in watts by degree.
        a = drive[:, 0]*B[:, :, 3].conj()-drive[:, 1]*B[:, :, 2].conj()
        b = B[:, :, 0]*drive[:, 3].conj()-B[:, :, 1]*drive[:, 2].conj()
        return -scale*(a+b).real.sum(axis=1)/k**2

    # Apply angular momentum matrices on the incident side for the
    # linear term. Cartesian transverse components are real combinations.
    drive = series["drive"]
    i = np.flatnonzero(m < l)
    weights = np.sqrt((l[i]-m[i])*(l[i]+m[i]+1))[:, None]
    up, down = np.zeros_like(drive), np.zeros_like(drive)
    up[i+1] = weights*drive[i]
    down[i] = weights*drive[i+1]
    removed = np.stack([extinction(drive), extinction(series["weighted"][2]),
                        extinction((up+down)/2), extinction((up-down)/(2j)),
                        extinction(m[:, None]*drive)])
    uv = np.stack([B[:, :, 3]*far, B[:, :, 1]*far], axis=2)
    field = np.concatenate([uv[:, :, 0], uv[:, :, 1]], axis=1)@T
    field = field.reshape(len(B), 2, -1)
    # Group polarization products by the sum of their polynomial degrees.
    first = np.zeros((2*len(B)-1, 3))
    for i, a in enumerate(field):
        for j, b in enumerate(field):
            first[i+j] += scale*(w*(a.conj()*b).real.sum(axis=0))@rays
    data = dict(format="shell-pair-1", source=source, nominal=nominal,
                contrasts=list(contrasts), order=order, spin=series["spin"],
                wavelength_nm=series["wavelength_nm"], radius_nm=series["radius_nm"],
                irradiance_W_m2=series["irradiance_W_m2"],
                counter=[series["counter"].real, series["counter"].imag],
                removed_W=removed.tolist(), first_W=first.T.tolist(),
                channels_nm=np.stack([uv.real, uv.imag], axis=-1).tolist())
    json.dumps(data, allow_nan=False)
    return data


def read(*, table, contrast, angle_deg):
    """Evaluate at an enumerated signed contrast and a relative rotation about +z."""
    n, spin = table["order"], table["spin"]
    channels = table["channels_nm"]
    size = n*(n+2)
    if (table["format"] != "shell-pair-1" or type(n) is not int or not 1 <= n <= 24
            or spin not in (-1, 1) or not 2 <= len(channels) <= 9
            or any(len(row) != size for row in channels)
            or len(table["removed_W"]) != 5 or len(table["first_W"]) != 3
            or any(len(v) != len(channels) for v in table["removed_W"])
            or any(len(v) != 2*len(channels)-1 for v in table["first_W"])
            or any(type(x) not in (int, float) or not math.isfinite(x) or x <= 0
                   for x in (table["nominal"], table["wavelength_nm"], table["radius_nm"],
                             table["irradiance_W_m2"]))
            or any(type(v) not in (int, float) or not math.isfinite(v) for v in (contrast, angle_deg))):
        raise ValueError("invalid shell table or query")
    if contrast not in table["contrasts"]:
        return dict(status="uncovered", source=table["source"])
    s = contrast/table["nominal"]
    t = math.radians(angle_deg % 360)

    def poly(values):
        return math.fsum(v*s**i for i, v in enumerate(values))

    def rotate(v):
        x, y, z = v
        return [math.cos(t)*x-math.sin(t)*y, math.sin(t)*x+math.cos(t)*y, z]

    ext, thrust, *J = map(poly, table["removed_W"])
    first = list(map(poly, table["first_W"]))
    unit = table["irradiance_W_m2"]*1e-18
    watts = [0.]*(2*n+1)
    transverse = 0j
    amplitudes = []
    for degree in range(1, n+1):
        previous = None
        for m in range(-degree, degree+1):
            col = degree*(degree+1)+m-1
            pair = [complex(poly(row[col][p][0] for row in channels),
                            poly(row[col][p][1] for row in channels)) for p in (0, 1)]
            watts[n+m] += unit*sum(abs(a)**2 for a in pair)
            if previous is not None:
                factor = math.sqrt((degree+m)*(degree-m+1))
                transverse += unit*factor*sum(a.conjugate()*b for a, b in zip(pair, previous))
            previous = pair
            rotated = [a*cmath.exp(-1j*(m-spin)*t) for a in pair]
            amplitudes.append([[a.real, a.imag] for a in rotated])
    carried = [transverse.real, transverse.imag, math.fsum((i-n)*v for i, v in enumerate(watts))]
    omega = 2*math.pi*299792458e9/table["wavelength_nm"]
    torque = rotate([(a-b)/omega for a, b in zip(J, carried)])
    force = rotate([(a-b)/299792458 for a, b in zip([0, 0, thrust], first)])
    result = dict(status="computed", source=table["source"], contrast=contrast, angle_deg=angle_deg,
                  force_N=force, torque_vector_Nm=torque, net_W=ext-math.fsum(watts),
                  power_W=watts, m=list(range(-n, n+1)), channels_nm=amplitudes)
    json.dumps(result, allow_nan=False)
    return result


if __name__ == "__main__":
    print(json.dumps(read(**json.load(sys.stdin)), allow_nan=False))
