"""Axial torque comparison for the synthetic #903 sphere."""
import numpy as np
from os_photonics import session
from os_photonics.vacuum_stress import integrate, azimuthal_recoil


def check(run,loss,sign,cells=None,diagonal=False):
    r = 142.08
    z = np.ones(3)/np.sqrt(3) if diagonal else np.array([0.,0.,1.])
    x = np.array([1.,-1.,0.])/np.sqrt(2) if diagonal else np.array([1.,0.,0.])
    y = np.cross(z,x)
    pair = [[1/np.sqrt(2),0],[0,sign/np.sqrt(2)]]
    args = dict(wavelength_nm=532,force_irradiance_W_m2=1000,counter=dict(amplitude=[0,1]))
    index = [1.5,loss]
    if cells is None:
        out = run(dict(args,task="mie",n=index,radius_nm=r,max_order=12,incident_xy=pair))["result"]
        field = dict(terms=out["terms"])
        heat = out["standing"]["absorption_nm2"]
    else:
        pol = np.column_stack([x,sign*y])/np.sqrt(2)
        sphere = dict(radius_nm=r,n=index,diameter_cells=cells,match_sixth=True,
                      linear_correction=True,radial_correction=True)
        out = run(dict(args,task="voxeliter",sphere=sphere,direction=z.tolist(),
                       polarization=pol.tolist(),pair_cache_bytes=1048576,max_cells=512))["result"]
        if out["status"] != "converged":
            raise ArithmeticError(out["status"])
        heat = out["absorption_nm2"]
        field = dict(moments=out["moments"])
    target = sign*heat*1e-15*532e-9/(2*np.pi*299792458)
    torque = []
    for nodes in (24,40):
        result = integrate(**field,source="synthetic circular",wavelength_nm=532,object_nm=r,
                           surface_nm=2.2*r,counter=[0,1],irradiance_W_m2=1000,
                           nodes=nodes,direction=z,polarization=x,jones=pair)
        torque.append(z@result["torque_Nm"])
    if cells is not None:
        # Independent angular momentum check on the same dipole moments.
        for count in (25,41):
            result = azimuthal_recoil(**field,direction=z,wavelength_nm=532,irradiance_W_m2=1000,
                                      spin=sign,nodes=16,azimuths=count)
            area = result["scattering_nm2"]
            modes = result["m"]
            closure = target+result["excess_torque_Nm"]-torque[-1]
            if abs(closure)>1e-33 or abs(sum(area)-out["scattering_nm2"])>.001:
                raise ArithmeticError((closure,sum(area),out["scattering_nm2"]))
        print("dominant other channels",sorted(
            [(a,m) for a,m in zip(area,modes) if m!=sign],reverse=True)[:2],"closure",closure)
    print(loss,sign,cells,"diagonal" if diagonal else "axis",target,*torque,
          "difference",torque[-1]-target,"pass",*[bool(abs(t-target)<=1e-32) for t in torque])


if __name__ == "__main__":
    with session() as run:
        for loss in (.01,0):
            for sign in (1,-1):
                check(run,loss,sign)
                for cells in (6,7,8):
                    for diagonal in (False,True):
                        check(run,loss,sign,cells,diagonal)
