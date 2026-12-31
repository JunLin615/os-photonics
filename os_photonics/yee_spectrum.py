"""Infinite-lattice comparison for a finite real current history."""
from .yee3d import C, EPS
from .open3d import _edges, _dyadic
import numpy as np


def compare(case, result, wavelengths_nm, nodes):
    if not case["probes"] or not wavelengths_nm or type(nodes)!=int or not 8<=nodes<=48:
        raise ValueError("use probes, wavelengths and 8 to 48 Green quadrature nodes")
    dt = result["dt_s"]
    dx = case["pitch_nm"]*1e-9
    edges = {}
    def add(key):
        return edges.setdefault(key,len(edges))

    def port(p):
        a = "xyz".index(p["axis"])
        # open3d centers its first voxel at the origin.
        return add((tuple(2*i+(a==j)-1 for j,i in enumerate(p["ijk"])),a))

    drives = [port(d) for d in case["drives"]]
    probes = [port(p) for p in case["probes"]]
    voxels = [[add(key) for key in _edges(c["ijk"])] for c in case["cells"]]
    xyz,axes = map(np.array,zip(*edges))
    if len(edges)>640 or np.ptp(xyz,axis=0).max()>20:
        raise ValueError("dense comparison limited to 640 edges spanning 10 pitches")
    times = np.arange(case["steps"])
    def pair(a):
        return np.stack((a.real,a.imag),axis=-1).tolist()

    for wavelength in wavelengths_nm:
        if type(wavelength) not in (int,float) or not wavelength>0:
            raise ValueError("require positive vacuum wavelengths")
        angle = np.pi*C*dt/(wavelength*1e-9)
        omega = 2*np.sin(angle)/dt
        t = omega*dx/C
        if not (angle<np.pi/2 and .15<=t<=1):
            raise ValueError("require sub-Nyquist line and discrete k dx in [0.15,1]")
        freq = omega/np.cos(angle)
        chi = np.zeros(len(edges),complex)
        for c,ids in zip(case["cells"],voxels):
            value = c["epsilon_r"]-1+1j*c["sigma_S_m"]/(EPS*freq)
            for pole in c.get("lorentz",[]):
                w2 = pole["omega_rad_s"]**2
                value += pole["delta_epsilon"]*w2/(w2-freq**2-1j*pole["gamma_s_inv"]*freq)
            chi[ids] += value/4
        current = np.zeros(len(edges),complex)
        weights = dt*np.exp(2j*angle*(times+.5))
        for d,i in zip(case["drives"],drives):
            current[i] += weights@d["J_A_m2"]
        moment = 1j*current/(EPS*omega)
        sampled = np.array([p["E_V_m"] for p in result["probes"]])@(
            dt*np.exp(2j*angle*(times+1)))

        def reference(n):
            g = _dyadic(t,xyz,axes,n)
            return np.linalg.solve(np.eye(len(edges))-g*chi,g@moment)[probes]

        coarse,field = reference(nodes),reference(2*nodes)
        norm = np.linalg.norm(field)
        yield dict(wavelength_nm=wavelength,nodes=[nodes,2*nodes],
                   trace_V_s_m=pair(sampled),infinite_V_s_m=pair(field),
                   difference_V_s_m=pair(sampled-field),
                   relative_l2=float(np.linalg.norm(sampled-field)/norm) if norm else None,
                   quadrature_change_V_s_m=float(np.linalg.norm(coarse-field)))
