"""Two calibrated synthetic pump ratios and a third, withheld wavelength."""
from os_photonics import session
from os_photonics.film_loads import film_loads
from os_photonics.patch_forecast import patch_forecast
from os_photonics.patch_span import patch_span
from os_photonics.guided_strip import guided_strip
from patch_forecast import TRAIN, observation, L, BASE, rectangle, influence


def pump(wavelength, run):
    k = {450: .5, 488: 1., 532: 2., 610: 1.5, 700: 4.}[wavelength]
    R = k*k/(4+k*k)
    point = dict(point_m=[L/4, L/2, 0], normal=[0, 0, -1], tangent=[1, 0, 0],
                 polarization="s", angle_deg=0, wavelength_nm=wavelength,
                 layers=[dict(n=[1, k], thickness_nm=2000)], front_W=.25, rear_W=0, gamma=[0, 0])
    actual = film_loads(source="synthetic pump", patches=[point], run=run)
    heat, force = .25*(1-R), .25*(1+R)/299792458
    eh = abs(actual["heat"]["total_W"]/heat-1)
    ef = abs(actual["force"]["forces_N"][0][2]/force-1)
    print(wavelength, "opaque relative differences", eh, ef)
    assert max(eh, ef) <= 1e-9
    area = L**2/2
    return dict(source=f"opaque pump {wavelength} nm", footprint=rectangle(0, L/2, L),
                flux_W_m2=[heat/area]*4, traction_Pa=[[0, 0, force/area]]*4)


def reference(row):
    model = dict(BASE, flux_W_m2=row["flux_W_m2"][0], pressure_Pa=row["traction_Pa"][0][2])
    ref = guided_strip(**model, strip_m=[0, L/2], modes=50000)
    d = ref["opd_m"]["joint"]
    t = ref["tail_m"]["joint"]+1e-20
    return [d-t, d+t]


def predict(run):
    rows = [observation(w) for w in TRAIN]
    second, first, test = [pump(w, run) for w in (450, 532, 700)]
    assert first["flux_W_m2"] == rows[5]["flux_W_m2"]
    assert first["traction_Pa"] == rows[5]["traction_Pa"]
    sensor = influence(8)
    output = []
    for training in (rows, rows+[dict(second, interval=reference(second))]):
        span = patch_span(sensitivity=sensor, observations=training, forecast=test)
        print(span, flush=True)
        result = patch_forecast(sensitivity=sensor, observations=training, forecasts=[test])
        if result["status"] == "computed":
            row = result["forecasts"][0]
            print(row["nominal"], row["outer"], row["inner"], flush=True)
            output.append(row)
        else:
            print(result["status"], result["training"].get("separator"))
            output.append(None)
    return test, output


if __name__ == "__main__":
    with session() as run:
        predict(run)
