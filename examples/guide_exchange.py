"""Subcell guide heating to the pinned Cartesian Physics receiver."""
import json
from math import prod
from os_photonics import solve
from os_physics import solve as physics

params = solve(dict(task="examples"))["guideheat"]
exchange = dict(length_y_m=1e-4, incident_W=1e-3, reference_m=[0, 0, 0])
k, bath = 1.0, 300.0
for pol in ("TE", "TM"):
    for side in ("left", "right"):
        opt = solve(dict(params, exchange=exchange, polarization=pol, side=side))["result"]
        out = opt["exchange"]
        grid = out["grid"]
        nx, ny, nz = grid["shape"]
        h, length, d = grid["spacing_m"]
        assert [nx, ny, nz] == [16, 1, 6] and grid["frame"] == "bench"
        assert abs(grid["origin_m"][2]+d) < 1e-20
        volume = prod(grid["spacing_m"])
        power = [q*volume for q in grid["generation_W_m3"]]
        assert abs(sum(power)/out["total_W"]-1) < 1e-10
        assert abs(sum(power)/exchange["incident_W"]-(1-opt["R"]-opt["T"])) < 1e-10
        # Independent check of the absorbing parent index and placement.
        for i, w in enumerate(power):
            assert (w > 0) == (i % nx in (6, 7) and i // nx in (2, 3))
        for axis in ("x", "z"):
            boundary = {axis+"-": dict(temperature_K=bath)}
            thermal = physics(dict(kind="thermal", grid=dict(grid, k_W_mK=k, faces=boundary)))
            assert abs(sum(thermal["environment_W"])/sum(power)-1) < 1e-7
            ix = axis == "x"
            pitch, count, area = (h, nx, length*d*nz) if ix else (d, nz, length*h*nx)
            depths = [i % nx if ix else i // nx for i in range(len(power))]
            far = [t-bath for j, t in zip(depths, thermal["temperature_K"]) if j == count-1]
            rise = sum(far)/len(far)
            moment = sum((j+0.5)*pitch*w for j, w in zip(depths, power))
            assert abs(rise-moment/(area*k)) < 1e-9
            center = (7 if ix else 3)*pitch*sum(power)/(area*k)
            if pol == "TE":
                assert abs(rise-center) < 1e-9
            elif ix:
                assert rise < center-1e-3
            else:
                assert (rise < center) == (side == "left")
            print(json.dumps(dict(pol=pol, side=side, axis=axis, absorbed_W=sum(power),
                                  rise_K=rise, center_bias_K=center-rise)))
