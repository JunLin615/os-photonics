"""Resolve vector momentum errors in the beam frame on a fixed sphere grid."""
import numpy as np
from os_photonics import session


def components(points, volumes, sampled, solved, nodes, responses=None):
    """Return force contributions in N for the fixed #903 illumination."""
    mu, w = np.polynomial.legendre.leggauss(nodes)
    phi = np.arange(2*nodes)*np.pi/nodes
    rho = np.sqrt(1-mu**2)[:, None]
    u = np.stack((rho*np.cos(phi), rho*np.sin(phi),
                  np.broadcast_to(mu[:, None], (nodes, len(phi)))), axis=-1).reshape(-1, 3)
    weights = np.repeat(w, len(phi))*np.pi/nodes
    k = 2*np.pi/532
    pol = volumes*((1.5+.01j)**2-1)
    transform = np.exp(-1j*k*(u@points.T))*(pol*k**2/(4*np.pi))
    phase = np.exp(1j*k*points[:, 2])

    def project(field):
        far = transform@field
        trans = far - u*np.sum(u*far, axis=1)[:, None]
        work = k*np.imag(np.sum((phase.conj()+1j*phase)*pol*field[:, 0]))
        return trans, np.array([0.,0.,work])

    def recoil(a, b):
        return (weights*np.sum((a.conj()*b).real, axis=1))@u

    base, work = project(sampled)
    change = solved-sampled
    boundary = (volumes < volumes.max()*(1-1e-9))[:, None]
    rows = [work-recoil(base, base)]
    if responses is None:
        responses = [change*boundary, change*~boundary]
    for field in responses:
        delta, dw = project(field)
        rows.append(dw-2*recoil(base, delta))
    total, _ = project(change)
    rows.append(-recoil(total, total))
    return np.array(rows)*1e-15/299792458


def audit(run, diameter, diagonal, eighth, probe=False, cubic=False):
    z = np.array([1.,1.,1.])/np.sqrt(3) if diagonal else np.array([0.,0.,1.])
    x = np.array([1.,-1.,0.])/np.sqrt(2) if diagonal else np.array([1.,0.,0.])
    frame = np.stack((x,np.cross(z,x),z))
    radius = 142. if eighth else 142.08
    common = dict(wavelength_nm=532, force_irradiance_W_m2=1000, counter=dict(amplitude=[0,1]))
    sphere = dict(radius_nm=radius, n=[1.5,.01], diameter_cells=diameter, linear_correction=True)
    sphere.update(dict(match_eighth=True) if eighth else dict(match_sixth=True,radial_correction=True))
    sphere["cubic_correction"] = cubic
    case = dict(common, task="voxeliter", max_cells=512, sphere=sphere,
                pair_cache_bytes=1048576, direction=z.tolist(), polarization=x.tolist())
    if probe:
        case["rtol"] = 1e-12
    grid = run(case)["result"]
    if grid["status"] != "converged":
        raise ArithmeticError(grid["status"])
    sites = grid["moments"]
    points = np.array([m["center_nm"] for m in sites])@frame.T
    volumes = np.array([m["material_volume_nm3"] for m in sites])
    ref = run(dict(common, task="mie", radius_nm=radius, n=sphere["n"],
                   interior_nm=points.tolist(), max_order=12))["result"]
    sampled = np.array([f["E"] for f in ref["interior"]])@np.array([1,1j])
    solved = (np.array([m["material_field"] for m in sites])@np.array([1,1j]))@frame.T
    responses = None
    if probe:
        lab = sampled@frame
        rows = [dict(ijk=m["ijk"], selected=m["fill_fraction"] < 1-1e-9,
                     E=[[float(v.real),float(v.imag)] for v in field])
                for m,field in zip(sites, lab)]
        result = run(dict(case, defect_probe=rows))["result"]["defect_probe"]
        responses = []
        for key in ("selected", "complement"):
            part = result[key]
            if part["status"] != "converged":
                raise ArithmeticError(part["status"])
            responses.append((np.array(part["delta_E"])@np.array([1,1j]))@frame.T)
        np.testing.assert_allclose(sum(responses), solved-sampled, atol=1e-10, rtol=0)
    coarse, fine = [components(points, volumes, sampled, solved, n, responses) for n in (10,14)]
    force = frame@grid["momentum"]["force_N"]
    np.testing.assert_allclose(fine, coarse, atol=1e-29, rtol=0)
    np.testing.assert_allclose(fine.sum(axis=0), force, atol=1e-29, rtol=0)
    target = np.array([0,0,ref["standing"]["longitudinal_N"]])
    print("order, cells, diagonal", 8 if eighth else 6, diameter, diagonal)
    print("target, sampled, boundary linear, interior linear, quadratic, solved [1e-22 N]")
    print(np.round(np.vstack([target, fine, force])*1e22, 6))


if __name__ == "__main__":
    import sys
    probe = "--defect" in sys.argv
    cubic = "--cubic" in sys.argv
    print("Cubic harmonics", cubic)
    print("Grouped by", "defect source" if probe else "field location")
    with session() as run:
        for diameter in (6,7,8):
            for diagonal in (False, True):
                audit(run, diameter, diagonal, False, probe, cubic)
            audit(run, diameter, False, True, probe, cubic)
