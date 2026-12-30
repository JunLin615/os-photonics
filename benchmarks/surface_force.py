"""Check the far-field momentum against finite surfaces, #903."""
import numpy as np
from os_photonics import session
from os_photonics.vacuum_stress import integrate
from radial_reference import request


def check(run,gradient=None,diagonal=False):
    R = 142.08
    q = request(532,R,gradient or 0)
    args = dict(source="synthetic",wavelength_nm=532,object_nm=R,
                irradiance_W_m2=1000,counter=[0,1])
    if gradient is not None:
        row = run(q)["result"]
        args.update(terms=row["terms"])
        force = [0,0,row["standing"]["longitudinal_N"]]
        absorption = row["standing"]["absorption_nm2"]
    else:
        axis = np.ones(3)/np.sqrt(3) if diagonal else np.array([0,0,1])
        pol = np.array([1,-1,0])/np.sqrt(2) if diagonal else np.array([1,0,0])
        args.update(direction=axis.tolist(),polarization=pol.tolist())
        sphere = dict(radius_nm=R,n=[1.5,.01],diameter_cells=6,linear_correction=True,
                      radial_correction=True,match_sixth=True)
        row = run(dict(task="voxeliter",sphere=sphere,wavelength_nm=532,
                       direction=args["direction"],polarization=args["polarization"],
                       force_irradiance_W_m2=1000,counter=q["counter"],pair_cache_bytes=1048576))["result"]
        if row["status"] != "converged":
            raise ArithmeticError(row["status"])
        args.update(moments=row["moments"])
        force = row["momentum"]["force_N"]
        absorption = row["absorption_nm2"]
    print("gradient",gradient,"diagonal",diagonal,"target",force,absorption)
    for scale in (1.6,2.2):
        for n in (16,24,40):
            out = integrate(**args,surface_nm=scale*R,nodes=n)
            df = np.linalg.norm(np.subtract(out["force_N"],force))
            da = abs(out["absorption_nm2"]-absorption)
            print(scale,n,df,da,bool(df<=1e-27 and da<=.001))


if __name__ == "__main__":
    with session() as run:
        for d in (-.001,.001):
            check(run,d)
        for diagonal in (False,True):
            check(run,diagonal=diagonal)

    # Additional controls outside the preregistered comparison.
    # A transverse, displaced point dipole has no intrinsic torque
    # in this single linearly polarized plane wave.
    offset = np.array([24.,-31.,0.])
    k = 2*np.pi/532
    alpha = 800+35j
    scattering = 8*np.pi*k**4*abs(alpha)**2/3
    extinction = 4*np.pi*k*alpha.imag
    force = np.array([0,0,extinction])*1e-15/299792458
    dipole = dict(center_nm=offset.tolist(),moment_nm3=[[alpha.real,alpha.imag],[0,0],[0,0]])
    sample = integrate(source="point dipole", wavelength_nm=532, irradiance_W_m2=1000,
                       surface_nm=175, object_nm=50, counter=[0,0], nodes=24, moments=[dipole])
    np.testing.assert_allclose(sample["force_N"],force,atol=1e-34,rtol=1e-11)
    np.testing.assert_allclose(sample["torque_Nm"],np.cross(offset*1e-9,force),
                               atol=1e-41,rtol=1e-11)
    np.testing.assert_allclose(sample["absorption_nm2"],extinction-scattering,rtol=1e-11)
