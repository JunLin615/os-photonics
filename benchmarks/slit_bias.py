"""Seek a concrete common-pointing sign reversal under counter-beam imbalance."""
from os_photonics import solve
from os_photonics.utilities import guide
from os_photonics.slit_solve import _compare
from os_photonics.slit_direction import _force,_coefficients
from slit_solve import fields
from radial_reference import reference


def trial(a):
    q = guide("slit_direction")["example"]["study"]
    del q["correlated"]
    z = (1+a)*1j
    for row in q["readings"]:
        del row["weight"]
        row["counter"][1] *= 1+a
    report = _coefficients(532,142.08,[1.5,.01],12,.02,q["index_radius"])
    c,r,d,_ = _force(report,532,z,1000)
    window = ([1e22*r,1e22*d.real,-1e22*d.imag],.01-1e22*c,10-1e22*c)
    result = _compare(study=q,phases=32,correlated=True,linear_window=window)
    prop = result["candidate"]
    groups = {str(i):prop["groups"][row["group"]] for i,row in enumerate(q["readings"][::2])}
    n = complex(*prop["n"])
    values = list(fields(q["readings"][::2],532,prop["radius_nm"],0,n,groups))
    f = reference(532,prop["radius_nm"],0,mean=n,counter=z)["force"]
    model = dict(task="mie",wavelength_nm=532,radius_nm=prop["radius_nm"],n=prop["n"],
                 max_order=12,counter=dict(amplitude=[0,z.imag]),force_irradiance_W_m2=1000)
    force = solve(model)["result"]["standing"]["longitudinal_N"]
    if not abs(force-f)<=1e-28:
        raise ArithmeticError("force disagreement")
    error = max(abs(x-complex(*row["observed"])) for x,row in zip(values,q["readings"]))
    delta = max(abs(x-complex(*y)) for x,y in zip(values,result["check"]["predicted"]))
    witness = f>1e-28 and result["check"]["upper"]<=1e-4 and error+1e-7<=1e-4 and delta<=1e-7
    print(a,prop,"force",f,"error",error,"delta",delta,"opposite",witness,flush=True)


if __name__=="__main__":
    for a in (-1e-4,-1e-3):
        trial(a)
