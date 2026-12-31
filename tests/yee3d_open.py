"""Synthetic zero-net-charge pulse in a lossy scattering box."""
import numpy as np
from os_photonics.yee3d import solve

def pulse(layers, steps=120, method=None, **options):
    t = np.arange(steps)-14
    j = t*np.exp(-(t/4)**2)
    case = dict(source="synthetic", shape=[10,9,8], pitch_nm=40, courant=.52, steps=steps,
                cells=[dict(ijk=[6,4,4],epsilon_r=2,sigma_S_m=5000,lorentz=[
                    dict(omega_rad_s=3e15,gamma_s_inv=5e14,delta_epsilon=.4)])],
                drives=[dict(ijk=[4,4,4],axis="z",J_A_m2=j.tolist())],
                probes=[dict(ijk=[6,4,4],axis="z"),dict(ijk=[3,3,5],axis="x")])
    if layers:
        case.update(absorber=dict(layers=layers,strength=12))
        if method:
            case["absorber"]["method"] = method
    return solve(**case, **options)

def signal(r):
    return np.array([p["E_V_m"] for p in r["probes"]])

if __name__ == "__main__":
    closed,thin,wide,ref = map(pulse,(0,3,7,14))
    for r in (thin,wide,ref):
        assert r["absorber_J"]>r["dissipated_J"]>0
        assert abs(r["balance_J"])<1e-12*r["work_J"]
        assert r["dissipated_J"]==r["cells"][0]["dissipated_J"]
    errs = [np.linalg.norm(signal(r)-signal(ref))/np.linalg.norm(signal(ref))
            for r in (closed,thin,wide)]
    print(errs,wide["balance_J"],wide["absorber_J"]/wide["work_J"])
    assert errs[0]>errs[1]>errs[2] and errs[2]<.05
    assert pulse(7,150)["computational_shape"]==wide["computational_shape"]
