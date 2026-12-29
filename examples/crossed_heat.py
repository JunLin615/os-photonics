"""A doubly periodic L-shaped absorber on a homogeneous conductor."""
import json
from os_photonics import solve
from os_photonics.subcell import periodic_tile
from os_physics import solve as thermal


def run(h, move=False):
    indices = [[1, [2.4, .1], 1], [1, [2.4, .1], [2.4, .1]], [1, 1, 1]]
    if move:
        indices = [[row[-1], *row[:-1]] for row in [indices[-1], *indices[:-1]]]
    near = dict(source="synthetic L tile", incident_W_m2=1e8, subpixels=4,
                z_intervals=8, volume=dict(origin_m=[0]*3, atol=.004))
    case = dict(task="crossed", indices=indices, wavelength_nm=600, angle_deg=19, azimuth_deg=31,
                period_nm=500, period_y_nm=435, thickness_nm=80, harmonics=h, nearfield=near)
    field = solve(case)["result"]["nearfield"]
    heat = field["heat"]
    problem = periodic_tile(heat, k_W_mK=1, bath_K=300)
    result = thermal(problem)
    nx, ny, nz = heat["grid"]["shape"]
    rise = [x-300 for x in result["temperature_K"]]
    mean = sum(rise[:nx*ny])/(nx*ny)
    total = heat["total_W"]
    expected = total*(80e-9-heat["centroid_z_m"]-heat["shift_z_m"])/(500e-9*435e-9)
    assert abs(mean-expected) < 1e-8
    assert abs(sum(result["environment_W"])/total-1) < 1e-6
    print(json.dumps(dict(tile_h=h, translated=move, total_W=total, mean_K=mean,
                          peak_K=max(rise), volume_error=field["volume_error"])))
    return rise, total


coarse, watts = run(1)
shifted, _ = run(1, True)
assert max(abs(coarse[i]-shifted[i//144*144+(i//12+4)%12*12+(i+4)%12])
           for i in range(len(coarse))) < 1e-7
fine, high = run(2)
assert high/watts > 1.3 and abs(max(fine)-max(coarse)) > .01
