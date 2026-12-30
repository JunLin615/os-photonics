"""How much can an absorbing sphere hide in its central region?"""
from os_photonics import solve
from os_photonics.contrast_bound import bound
from radial_reference import reference
import numpy as np


def core(wave, fraction, delta):
    # Core-shell model. The reference is uniform with a bookkeeping split.
    n = 1.5+.01j
    r = 142.08
    angles = [0,45,90,135,180]
    def sphere(index,z):
        layers = [dict(n=[index.real,index.imag],outer_nm=r*fraction),
                  dict(n=[n.real,n.imag],outer_nm=r)]
        return dict(task="radialsphere",layers=layers,source="synthetic",steps=128,
                    wavelength_nm=wave,max_order=12,angles_deg=angles,
                    counter=dict(amplitude=[0,z]),force_irradiance_W_m2=1000)
    changed = n+delta
    check = dict(task="coatedsphere",core_radius_nm=r*fraction,radius_nm=r,
                 wavelength_nm=wave,core_n=[changed.real,changed.imag],
                 shell_n=[n.real,n.imag],angles_deg=angles,max_order=14)
    direct, reverse, layered = [row["result"] for row in solve(
        [sphere(n,1),sphere(n,0),check])]
    # Use a concentric region so that every reciprocal channel has
    # identical single-beam absorption by rotational symmetry.
    result = bound(source="synthetic core, calculated reference losses",wavelength_nm=wave,
                   direct_nm2=direct["layer_absorption_nm2"][0],
                   reciprocal_nm2=reverse["layer_absorption_nm2"][0],
                   relative_contrast=abs((n+delta)**2-n**2)/(n*n).imag)
    ref = reference(wave,r,0,angles_deg=angles)["amplitude"]
    values = np.array([[complex(*row[key]) for key in ("S1","S2")]
                       for row in layered["angular"]])
    values += values[::-1].copy()*np.array([1j,-1j])
    actual = np.max(abs(values-ref))
    print("core",fraction,delta,"maximum sampled",actual,"bound",result["amplitude_change"])
    if not actual <= result["amplitude_change"]:
        raise ArithmeticError("core comparison failed")


if __name__ == "__main__":
    for f in (.1,.25,.5,.9):
        core(488,f,.001)
        core(488,f,-.0005j)
