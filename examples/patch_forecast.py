"""Synthetic predictions frozen before sampling the continuum holdouts."""
from guided_adjoint import influence
from patch_influence import observation, WIDTHS
from guided_strip import BASE, L
from patch_observable import rectangle
from os_photonics.patch_forecast import patch_forecast


TRAIN = (*WIDTHS, .125, .25, .375, .5, .75, .875)
TEST = [i/16 for i in (1, 3, 5, 7, 11, 13, 15)]


def predict():
    rows = [observation(w) for w in TRAIN]
    forecasts = [dict(source=f"unseen strip {w}", footprint=rectangle(0, w*L, L),
                      flux_W_m2=[BASE["flux_W_m2"]]*4, traction_Pa=[[0, 0, BASE["pressure_Pa"]]]*4)
                 for w in TEST]
    result = patch_forecast(sensitivity=influence(8), observations=rows, forecasts=forecasts)
    for row in result["forecasts"]:
        print(row["source"], row["nominal"], row["outer"], row["inner"])
    return result


if __name__ == "__main__":
    predict()
