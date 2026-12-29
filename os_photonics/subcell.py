"""Transfer open2d, harmonic or linefocus heating to quarter-cell volumes."""
from math import fsum, isclose, isfinite, prod


def quarter_grid(heat):
    """Uniformly fill each staggered half-volume. No subcell optical solve."""
    grid, power, halves = heat["grid"], heat["power_W"], heat["half_cell_W"]
    nx, ny, nz = grid["shape"]
    h, length, d = grid["spacing_m"]
    origin = grid["origin_m"]
    source = heat["source"]
    if (not isinstance(source, str) or not source.strip() or grid["frame"] != "bench"
            or not all(type(x) is int and x > 0 for x in (nx, ny, nz)) or ny != 1
            or len(origin) != 3 or not all(isfinite(x) and x > 0 for x in (h, length, d))):
        raise ValueError("expected a labeled one-row bench volume")
    spacing = [h/2, length, d/2]
    shape = [2*nx, 1, 2*nz]
    volume = prod(spacing)
    if (not isfinite(volume) or volume <= 0 or any(
            not (isfinite(o) and isfinite(o+n*s) and o < o+s/2 and o+(n-.5)*s < o+n*s)
            for o, s, n in zip(origin, spacing, shape))):
        raise ValueError("unresolved coordinates")
    if halves is not None and set(halves) != {"x_minus", "x_plus", "z_minus", "z_plus"}:
        raise ValueError("expected all staggered components")
    for row in [power, grid["generation_W_m3"], *(halves or {}).values()]:
        if len(row) != nx*nz or not all(isfinite(x) and x >= 0 for x in row):
            raise ValueError("malformed power or density")
    watts = [0.0]*(4*nx*nz)
    deltas = []
    for i, p in enumerate(power):
        if not isclose(p, grid["generation_W_m3"][i]*volume*4, rel_tol=1e-10):
            raise ValueError("power and density disagree")
        z, x = divmod(i, nx)
        pieces = []
        for b, zn in enumerate(("z_minus", "z_plus")):
            for a, xn in enumerate(("x_minus", "x_plus")):
                w = p/4 if halves is None else (halves[xn][i]+halves[zn][i])/2
                watts[(2*z+b)*2*nx+2*x+a] = w
                pieces.append(w)
        deltas.append(abs(fsum(pieces)-p))
    total = fsum(watts)
    if (not isclose(total, heat["total_W"], rel_tol=1e-10)
            or fsum(deltas) > 1e-10*total or not all(isfinite(w/volume) for w in watts)):
        raise ValueError("staggered source inconsistent with cell power")
    offset = [0., 0., 0.]
    if halves is not None:
        for j, key in [(0, "x"), (2, "z")]:
            offset[j] = spacing[j]/2*fsum(p-m for p, m in zip(
                halves[key+"_plus"], halves[key+"_minus"]))
    return dict(source=source, total_W=total, cell_l1_W=fsum(deltas),
                moment_change_W_m=offset,
                grid=dict(frame="bench", shape=shape, origin_m=list(origin), spacing_m=spacing,
                          generation_W_m3=[w/volume for w in watts]))


def periodic_strip(heat, *, k_W_mK, bath_K):
    """One optical period, homogeneous conduction, rear isothermal plane."""
    data = quarter_grid(heat)
    grid = data["grid"]
    if not all(isfinite(x) and x > 0 for x in (k_W_mK, bath_K)):
        raise ValueError("positive conductivity and absolute temperature required")
    nx, _, nz = grid["shape"]
    dx, length, dz = grid["spacing_m"]
    # Each periodic link spans two half cells, exactly one center spacing.
    g = k_W_mK*length*dz/dx
    if not isfinite(g) or g <= 0:
        raise ValueError("invalid seam conductance")
    links = [[(j+1)*nx-1, j*nx, g] for j in range(nz)]
    problem = dict(kind="thermal", links=links,
                   grid=dict(grid, k_W_mK=k_W_mK, faces={"z+": {"temperature_K": bath_K}}))
    return dict(source=data["source"], total_W=data["total_W"],
                moment_change_W_m=data["moment_change_W_m"], problem=problem)


def periodic_tile(heat, *, k_W_mK, bath_K):
    """One 2D-periodic heat tile with thermal links across both seams."""
    grid = heat["grid"]
    if (heat["status"] != "mapped" or not grid or grid["frame"] != "bench"
            or not all(isfinite(x) and x > 0 for x in (k_W_mK, bath_K))):
        raise ValueError("require mapped bench grid, conductivity and rear temperature")
    nx, ny, nz = grid["shape"]
    x, y, z = grid["spacing_m"]
    q = grid["generation_W_m3"]
    if (not all(type(i) is int and i > 0 for i in (nx, ny, nz)) or min(nx, ny) < 2
            or len(q) != nx*ny*nz or not all(isfinite(v) and v >= 0 for v in q)
            or not all(isfinite(v) and v > 0 for v in (x, y, z))
            or not isclose(fsum(q)*x*y*z, heat["total_W"], rel_tol=1e-9)):
        raise ValueError("inconsistent periodic heat tile")
    gx, gy = k_W_mK*y*z/x, k_W_mK*x*z/y
    links = []
    for k in range(nz):
        origin = nx*ny*k
        for j in range(ny):
            first = origin+nx*j
            links.append([first, first+nx-1, gx])
        for i in range(nx):
            links.append([origin+i, origin+i+nx*(ny-1), gy])
    return dict(kind="thermal", links=links,
                grid=dict(grid, k_W_mK=k_W_mK, faces={"z+": {"temperature_K": bath_K}}))
