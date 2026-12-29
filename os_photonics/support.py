"""Synthetic or user-supplied subfocus response to a finite thermal support."""
from math import fsum, isclose, isfinite


def support(calculation, *, substrate_cells, film_W_mK, substrate_W_mK, contact_m2K_W,
            bath_K, refinement=1):
    """Uniform layer conductivities, fixed z+ bath, other faces insulated."""
    request, result = calculation["input"], calculation["result"]
    if (request["task"] != "subfocus" or request["device"]["gap_nm"] != 0
            or result["status"] != "computed" or request["source"] != result["source"]):
        raise ValueError("require resolved subfocus output in direct contact")
    if (not all(type(v) is int and v > 0 for v in (substrate_cells, refinement))
            or not all(isfinite(v) and v > 0 for v in (film_W_mK, substrate_W_mK, bath_K))
            or not isfinite(contact_m2K_W) or contact_m2K_W < 0):
        raise ValueError("invalid thermal inputs")
    device = request["device"]
    q = result["generation_W_m3"]
    nz, nx = len(q), len(q[0])
    h, length = device["pitch_nm"]*1e-9, request["length_y_m"]
    if (not all(isfinite(v) and v > 0 for v in (h, length))
            or not nx or len(device["indices"]) != nz or result["length_y_m"] != length
            or any(len(row) != nx for row in q+device["indices"])
            or any(not isfinite(v) or v < 0 for row in q for v in row)
            or nx*(nz+substrate_cells)*refinement**2 > 100000):
        raise ValueError("invalid source grid or thermal budget")
    area = nx*h*length
    power = [fsum(row)*h*h*length for row in q]
    total = fsum(power)
    if not isclose(total, result["absorbed_W"], rel_tol=1e-10):
        raise ValueError("inconsistent deposited power")
    r = refinement
    width, depth = nx*r, (nz+substrate_cells)*r
    cut = width*nz*r
    sources = [v for row in q for _ in range(r) for v in row for _ in range(r)]
    tail = width*substrate_cells*r
    grid = dict(frame="bench", origin_m=[-nx*h/2, -length/2, -nz*h],
                shape=[width, 1, depth], spacing_m=[h/r, length, h/r],
                k_W_mK=[film_W_mK]*cut+[substrate_W_mK]*tail,
                generation_W_m3=sources+[0.]*tail,
                faces={"z+": dict(temperature_K=bath_K)})
    if contact_m2K_W:
        grid["contacts"] = [[cut-width+i, cut+i, contact_m2K_W] for i in range(width)]
    # Integrate laterally before solving the one-dimensional mean problem.
    jump = total/area*contact_m2K_W
    film = fsum(p*(nz-j-.5)*h for j, p in enumerate(power))/(area*film_W_mK)
    backing = total/area*substrate_cells*h/substrate_W_mK
    return dict(problem=dict(kind="thermal", grid=grid), source=result["source"],
                total_W=total, mean_contact_jump_K=jump,
                mean_front_rise_K=film+jump+backing, contact_index=cut)
