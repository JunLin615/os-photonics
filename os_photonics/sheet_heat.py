"""Local isotropic surface currents on finite, coherently illuminated patches."""
from math import fsum
from .aperture_patches import solve as propagate
from .finite_aperture import _number, _pair


def solve(*, screens, plane, **path):
    """Replace conductive sheets by their normal-incidence two-port coefficients."""
    optics, sheets = [], []
    for i,screen in enumerate(screens):
        if "sheet" not in screen:
            optics.append(screen)
            continue
        geometry = screen.copy()
        sheet = geometry.pop("sheet")
        if (set(geometry)-{"frame","shape","dx_nm","dy_nm","subcells"}
                or not isinstance(sheet["source"],str) or not sheet["source"].strip()
                or sheet["kind"] not in ("synthetic","measured","fitted")
                or sheet["wavelength_nm"]!=plane["wavelength_nm"]
                or not _pair(sheet["admittance_S"]) or sheet["admittance_S"][0]<0
                or not _number(sheet["heat_fraction"]) or not 0<=sheet["heat_fraction"]<=1):
            raise ValueError("require attributed passive sheet and heat fraction at this wavelength")
        y = complex(*sheet["admittance_S"])
        z = 376.730313/plane.get("n",1)
        t = 2/(2+z*y)
        r = -z*y/(2+z*y)
        optics.append(dict(geometry,r=[r.real,r.imag],t=[t.real,t.imag]))
        sheets.append((i,sheet,t))
    if not sheets:
        raise ValueError("supply at least one conductive upstream sheet")
    result = propagate(plane=plane,screens=optics,**path)
    records = []
    for i,sheet,t in sheets:
        f,b = result["incident_front"][i],result["incident_back"][i]
        geometry = screens[i]
        frame = geometry["frame"]
        dx,dy = geometry["dx_nm"],geometry["dy_nm"]
        rows,cols = geometry["shape"]
        points,watts = [],[]
        for j in range(rows):
            for k in range(cols):
                e2 = fsum(abs(t*sum(complex(*p[axis][j][k])*p["field_unit_v_m"]
                                    for p in (f,b)))**2 for axis in ("ex","ey"))
                watts.append(.5*sheet["admittance_S"][0]*e2*dx*dy*1e-18)
                points.append([(o+k*dx*u+j*dy*v)*1e-9 for o,u,v in
                               zip(frame["origin_nm"],frame["u"],frame["v"])])
        edges = [[a*length*1e-9 for a in frame[key]] for key,length in (("u",dx),("v",dy))]
        heat = [w*sheet["heat_fraction"] for w in watts]
        transfer = dict(source=sheet["source"],frame="bench",points_m=points,
                        power_W=heat,total_W=fsum(heat),cell_edges_m=edges)
        record = dict(index=i,sheet=sheet,absorbed_W=fsum(watts),pixel_absorbed_W=watts,
                      nonthermal_W=fsum(watts)-fsum(heat),
                      heat=transfer if result["status"]=="converged" else None)
        if "radiation" in result:
            loss = result["radiation"]["upstream"][i]["signed_loss_W"]
            record["loss_minus_absorbed_W"] = loss-fsum(watts)
        records.append(record)
    return dict(status=result["status"],optical=result,sheets=records)
