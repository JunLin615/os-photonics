"""Independent depth-moment check of the Cartesian heat interface."""
import json

from os_photonics import solve
from os_physics import solve as physics

request = solve({"task": "examples"})["volumegrid"]
volume = solve(dict(task="voxelheat", **request["optical"]))["result"]["volume"]
k, bath = 1.0, 300.0
area = 4e-16
z0 = request["grid"]["origin_m"][2]
power = sum(volume["power_W"])
# With an insulated top and a fixed bottom the steady top rise is
# the integral of z*q(z)/k measured from the bottom.
reference = sum((p[2]-z0)*w for p, w in zip(volume["points_m"], volume["power_W"]))/(area*k)
for n in [1, 2, 3, 4]:
    request["grid"].update(shape=[1, 1, n], spacing_m=[2e-8, 2e-8, 4e-8/n])
    mapped = solve(request)["result"]
    assert mapped["status"] == "mapped" and abs(mapped["mapped_W"]/power-1) < 1e-12
    grid = dict(mapped["grid"], k_W_mK=k, faces={"z-": {"temperature_K": bath}})
    result = physics(dict(kind="thermal", grid=grid))
    assert abs(sum(result["environment_W"])/power-1) < 1e-9
    # For uniform cells the insulated-side last center in this stencil
    # gives the reconstructed boundary temperature, not the exact center.
    rise = result["temperature_K"][-1]-bath
    delta = mapped["shift_m"][2]*power/(area*k)
    assert abs(rise-reference-delta) < 1e-9
    if n == 1:
        assert abs(delta) > 0.3
    elif n % 2 == 0:
        assert abs(delta) < 1e-10
    print(json.dumps(dict(depth_cells=n, rise_K=rise, reference_K=reference,
                          mapping_bias_K=delta, depth_shift_m=mapped["shift_m"][2])))
