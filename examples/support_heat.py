"""Change contact resistance and refine optical and thermal meshes separately."""
import json
from math import fsum
from os_photonics import solve
from os_photonics.support import support
from os_physics import solve as physics


def run(model, n, r, contact):
    mapped = support(model, substrate_cells=4*n, refinement=r, film_W_mK=1.,
                     substrate_W_mK=1.5, contact_m2K_W=contact, bath_K=300.)
    grid = mapped["problem"]["grid"]
    width = grid["shape"][0]
    interface = mapped["contact_index"]
    answer = physics(mapped["problem"])
    rise = [x-300 for x in answer["temperature_K"]]
    front = fsum(rise[:width])/width
    assert abs(front-mapped["mean_front_rise_K"]) < 1e-7
    assert abs(fsum(answer["environment_W"])/mapped["total_W"]-1) < 1e-6
    if contact:
        change = fsum(rise[interface-width:interface])-fsum(rise[interface:interface+width])
        dx = grid["spacing_m"][0]
        # Center-to-center temperatures include two half-cell drops.
        jump = change/width*contact/(contact+dx/2*(1+1/1.5))
        assert abs(jump-mapped["mean_contact_jump_K"]) < 1e-7
    return dict(front_K=front, peak_center_K=max(rise), jump_K=mapped["mean_contact_jump_K"])


case = solve({"task": "examples"})["subfocus"]
for pol in ("TE", "TM"):
    results = []
    for n in (1, 2, 3):
        row = [x for x in (1.4, [1.6, .05], 1.4) for _ in range(n)]
        device = dict(case["device"], pitch_nm=20/n, gap_nm=0, polarization=pol,
                      indices=[row]*(2*n))
        model = solve(dict(case, device=device))
        bare = run(model, n, 1, 0)
        coarse = run(model, n, 1, 2e-8)
        fine = run(model, n, 2, 2e-8)
        assert abs(fine["front_K"]-coarse["front_K"]) < 1e-7
        assert abs(fine["front_K"]-bare["front_K"]-fine["jump_K"]) < 1e-7
        results.append(model["result"]["absorbed_W"])
        print(json.dumps(dict(support_pol=pol, pitch_nm=20/n, absorbed_W=results[-1],
                              direct=bare, coarse=coarse, fine=fine)))
    assert (results[-1] > results[0]) == (pol == "TM")
