"""Withheld wavelengths with frozen complex projections. No weight search."""
from radial_reference import reference, np
from os_photonics.slit_family import bound, transport
from os_photonics.utilities import guide


def predict(wave, order, count):
    q = guide("slit_family")["example"]
    nodes, weights = np.polynomial.legendre.leggauss(count)
    values = []
    for row in q["readings"][::2]:
        t = row["angle_deg"]+q["slit_half_deg"]*nodes
        ref = reference(wave,142.08,.001,order=order,counter=complex(*row["counter"]),angles_deg=t)
        values.extend(weights@ref["amplitude"]/2)
    return np.asarray(values)


def project(q):
    geometry = [{k:v for k,v in row.items() if k!="observed"} for row in q["readings"]]
    settings = {k:q[k] for k in ("wavelength_nm","radius_nm","n","max_order","radius_error_nm",
                                 "index_radius","slit_half_deg","offset_limit_deg")}
    result = transport(**settings,design=geometry)
    if result["status"]!="computed":
        raise ArithmeticError(result)
    for row,w in zip(q["readings"],result["weights"]):
        row["weight"] = w


def challenge(adapt=False):
    extra = dict(observation_error=2e-6,differential_gain=1e-6,differential_offset_deg=.00002)
    waves = (405,395,400,410,415)
    for wave in waves+((385,390,420,425) if adapt else ()):
        q = guide("slit_family")["example"]
        q["wavelength_nm"] = wave
        if adapt:
            project(q)
        target = predict(wave,12,16)
        diff = max(abs(target-predict(wave,15,24)))
        if not diff <= 1e-7:
            print(wave,"unresolved",diff)
            continue
        for row,y in zip(q["readings"],target):
            if wave==405:
                assert abs(y-complex(*row["observed"])) < 1e-12
            row["observed"] = [float(y.real),float(y.imag)]
        print(wave,"reference change",diff)
        for settings in ({},extra):
            r = bound(**q,**settings)
            print("expanded" if settings else "base",r["status"],r.get("lower"),r.get("cost",{}).get("offset"))


if __name__ == "__main__":
    import sys
    challenge(sys.argv[1:]==["--transport"])
