"""Reuse a synthetic dispersive stack for two scattered-light receivers."""
import json
from os_photonics import solve_iter


def cases():
    detector = dict(x_axis=[1, 0, 0], distance_m=.1, size_m=[.001, .001], nodes=4)
    materials = dict(host=1, film=dict(source="synthetic",
                                       samples=[[500, 1.7, .06], [600, 1.6, .04]]))
    stack = [dict(indices=[["host", "film"]]), dict(indices=[[1.4, "host"]])]
    for wavelength in (500, 620, 532, 600):
        yield dict(task="array_patch", wavelength_nm=wavelength, source="synthetic",
                   pixel_nm=45, periods=[2, 2], layers=stack, missing=[[0, 1, 0]],
                   irradiance_W_m2=1000, materials=materials, background_n="host",
                   receivers=[dict(detector, axis=[0, 0, z]) for z in (1, -1)])


def sweep():
    requests = list(cases())
    for outcome in solve_iter(requests):
        row = dict(wavelength_nm=requests[outcome["line"]-1]["wavelength_nm"])
        if not outcome["ok"]:
            yield dict(row, status="error", error=outcome["error"])
            continue
        r = outcome["data"]["result"]
        row.update(status=r["status"], warnings=r["warnings"])
        if r["status"] == "computed":
            row.update(absorption_W=r["finite"]["absorption_W"],
                       periodic_W=r["periodic"]["absorption_W"],
                       periodic_specular_W=[a["specular_W"] for a in r["periodic"]["apertures"]],
                       scattered_W=[d["collected_W"] if d["status"] == "computed" else None
                                    for d in r["receivers"]],
                       receiver_status=[d["status"] for d in r["receivers"]],
                       mode_W=[d["mode_W"] if d["status"] == "computed" else None
                               for d in r["receivers"]])
        yield row


if __name__ == "__main__":
    for sample in sweep():
        print(json.dumps(sample, allow_nan=False))
