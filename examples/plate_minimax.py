"""Thickness-robust association in the D510 local strip. #7 8236048743."""
import json
from os_photonics.plate_minimax import minimax
from plate_space import prepare


def study():
    pairs = list(zip(prepare(64,8,[1]*3),prepare(64,8,[0]*3)))
    for thickness in ([500000,500100],[499500,500500]):
        for n in (128,2048):
            result = minimax(pairs=pairs,powers=[1]*3,left_power=1.5,left_bounds=[[0,1]]*3,
                             thickness_nm=thickness,panels=n)
            yield dict(thickness_nm=thickness,panels=n,**result)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False))
