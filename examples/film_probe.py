"""Synthetic checkerboard supports, with area-mean analytical displacements."""
from math import fsum, hypot, isclose, pi, sin, sqrt
from os_physics import solve
from os_photonics import session
from os_photonics.film_loads import film_loads
from os_photonics.film_probe import film_probe
from os_photonics.pupil_overlap import pupil_difference
from os_photonics.triangle_pupil import pupil_rule, triangle_pupil


L = 1e-4
K = 100.
E = 1e6
ALPHA = 1.5e-8
POWERS = [.75, .25, .25, .75]


def fixture(n, powers=POWERS):
    nodes, cells, faces, bath, patches, groups = [], [], [], [], [], []
    for j, watts in enumerate(powers):
        tile = solve(dict(kind="mesh", frame="bench", size_m=[L]*3, shape=[n]*3,
                          origin_m=[2*L*(j%2), 2*L*(j//2), 0]))
        offset = len(nodes)
        nodes.extend(tile["nodes_m"])
        cells.extend([[offset+i for i in row] for row in tile["tetrahedra"]])
        bath.extend(offset+i for i in tile["node_sets"]["z+"])
        weights = {}
        for triangle in tile["faces"]["z-"]:
            face = [offset+i for i in triangle]
            faces.append(face)
            area = L**2/(2*n*n)
            for i in face:
                weights[i] = weights.get(i, 0.)+area/3
            center = [fsum(x)/3 for x in zip(*(nodes[i] for i in face))]
            patches.append(dict(point_m=center, front_W=watts*area/L**2, rear_W=0, gamma=[0, 0],
                                normal=[0, 0, -1], tangent=[1, 0, 0], polarization="s", angle_deg=0,
                                layers=[dict(n=[1, 2], thickness_nm=2000)], wavelength_nm=532))
        groups.append(weights)
    fixed = [3*i+j for i in range(len(nodes)) for j in (0, 1)]+[3*i+2 for i in bath]
    structure = dict(frame="bench", nodes_m=nodes, tetrahedra=cells, material_ids=[0]*len(cells),
                     materials=[dict(E_Pa=E, nu=0, alpha_per_K=ALPHA)], fixed=fixed)
    return patches, dict(structure=structure, triangles=faces, conductivity_W_mK=[K],
                         bath_nodes=bath, reference_K=300, observe=[i for g in groups for i in g],
                         area_m2=[w for g in groups for w in g.values()], wavelength_nm=633,
                         tolerance_m=1e-12, max_angle_deg=.1)


def crease():
    # Unit square, z = |x-y| + 2x - 3y. The crease has mean 1/3,
    # second moment 1/6 and zero correlations with centered x and y.
    case = dict(nodes_m=[[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]],
                triangles=[[0, 1, 2], [3, 2, 0]], observe=[2, 0, 1, 3],
                opd_m=[-1, 0, 3, -2])
    row = triangle_pupil(**case, points_m=[[.5, .5, 0], [1, 0, 0]])
    assert row["sample_opd_m"] == [-.5, 3.]
    assert abs(row["piston_m"]+1/6) < 1e-14
    assert hypot(row["gradient"][0]-2, row["gradient"][1]+3) < 1e-14
    assert abs(row["plane_removed_rms_m"]-sqrt(1/18)) < 1e-14
    for wrong in (dict(points_m=[[2, 0, 0]]), dict(triangles=[[0, 1, 2], [2, 0, 1]]),
                  dict(triangles=[[0, 1, 2], [0, 1, 3]], points_m=[[.5, .1, 0]])):
        try:
            triangle_pupil(**dict(case, **wrong))
        except ValueError:
            continue
        raise AssertionError("invalid pupil coverage")


def separate(run, args, wave, common, reference, previous):
    exact = triangle_pupil(nodes_m=args["structure"]["nodes_m"], triangles=args["triangles"],
                           observe=args["observe"], opd_m=wave["opd_m"], points_m=common["points_m"])
    paths = exact["sample_opd_m"]
    # The common grid subdivides every face on every mesh. The three
    # interior points per subtriangle integrate the quadratic residual.
    check = run(dict(task="wavefront", frame="bench", source="fixed synthetic probe",
                     wavelength_nm=args["wavelength_nm"], **common,
                     displacement_m=[[0, 0, path/2] for path in paths]))["result"]
    integrated = exact["plane_removed_rms_m"]
    assert abs(integrated-check["plane_removed"]["rms_m"]) < 1e-23
    assert abs(exact["area_m2"]-4*L**2) < 1e-20
    reference_rms = .25*reference
    quadrature = wave["plane_removed"]["rms_m"]-integrated
    field = integrated-reference_rms
    weights = common["area_m2"]
    def difference(other):
        return sqrt(fsum(w*(a-b)**2 for w, a, b in zip(weights, paths, other))/fsum(weights))
    analytic = [reference*POWERS[int(x > 1.5*L)+2*int(y > 1.5*L)] for x, y, _ in common["points_m"]]
    change = difference(previous) if previous is not None else None
    return quadrature, field, difference(analytic), paths, change


def crossed():
    # Opposite diagonal creases |x-y| and |x+y-1| on the unit square.
    a = dict(nodes_m=[[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]],
             triangles=[[0, 1, 2], [0, 2, 3]], observe=list(range(4)), opd_m=[0, 1, 0, 1])
    b = dict(a, triangles=[[0, 1, 3], [1, 3, 2]], opd_m=[1, 0, 1, 0])
    full = pupil_difference(a, b)
    assert full["status"] == "full" and full["common_m2"] == 1
    assert abs(full["difference"]["plane_removed_rms_m"]-sqrt(1/6)) < 1e-14
    def shift(dx):
        moved = dict(b, nodes_m=[[x+dx, y, z] for x, y, z in b["nodes_m"]])
        return pupil_difference(a, moved)
    half = shift(.5)
    assert half["status"] == "partial" and half["common_m2"] == .5
    assert half["a"]["uncovered_by_face_m2"] == [.125, .375]
    assert half["b"]["uncovered_m2"] == .5
    assert abs(half["difference"]["rms_m"]-.25) < 1e-14
    empty = shift(1)
    assert empty["status"] == "disjoint" and empty["difference"] is None
    # Only one pupil is missing coverage. The affine difference x+2y
    # has its area mean at the centroid (1/3,1/3) of the common half.
    small = dict(b, triangles=[[0, 1, 3]], opd_m=[0, 1, 3, 2])
    partial = pupil_difference(small, dict(a, opd_m=[0]*4))
    assert partial["status"] == "partial" and not partial["a"]["uncovered_faces"]
    assert partial["b"]["uncovered_m2"] == .5
    assert abs(partial["difference"]["piston_m"]-1) < 1e-14
    gx, gy = partial["difference"]["gradient"]
    assert hypot(gx-1, gy-2) < 1e-14
    assert shift(2**-40)["status"] == "partial"
    # Detect a local overlap even though total input areas match.
    try:
        pupil_difference(a, dict(b, triangles=[[0, 1, 2], [0, 1, 3]]))
    except ValueError as exc:
        assert "overlap within b" in str(exc)
    else:
        raise AssertionError("accepted overlapping triangles")


def nonmatching(run, fine_args, fine_result, expected):
    def field(model, result):
        return dict(nodes_m=model["structure"]["nodes_m"], triangles=model["triangles"],
                    observe=model["observe"], opd_m=result["wavefront"]["joint"]["opd_m"])
    patches, args = fixture(3)
    loads = film_loads(source="synthetic checkerboard", patches=patches, run=run)
    a = field(args, film_probe(loads, **args, run=run))
    b = field(fine_args, fine_result)
    # Hold the receiver at a flat wavefront on exactly the four tiles.
    _, coarse = fixture(1)
    flat = dict(nodes_m=coarse["structure"]["nodes_m"], triangles=coarse["triangles"],
                observe=coarse["observe"], opd_m=[0]*len(coarse["observe"]))
    ideal = sin(pi*.5*expected/633e-9)**2
    losses = []
    for field_map in (a, b):
        response = pupil_difference(field_map, flat, wavelength_nm=633)
        assert response["status"] == "full"
        losses.append(response["coherent"]["loss"])
    print("Fixed flat receiver losses, 3, 4, continuum", *losses, ideal)
    assert losses[0] > losses[1] > ideal
    report = pupil_difference(a, b, wavelength_nm=633)
    assert report["status"] == "full"
    difference = report["difference"]
    # Independent Physics clipping and positive three-point quadrature.
    # Reverse B only to match the opposing-face overlap convention.
    def compact(pupil, sign):
        ids = {node: i for i, node in enumerate(pupil["observe"])}
        return dict(nodes_m=[pupil["nodes_m"][i] for i in ids],
                    triangles=[[ids[i] for i in face[::sign]] for face in pupil["triangles"]])
    left, right = compact(a, 1), compact(b, -1)
    common = solve(dict(kind="overlap", frame="bench", a=left, b=right, samples=True))
    assert isclose(common["area_m2"], report["common_m2"], rel_tol=1e-12)
    points, weights, displacements = [], [], []
    for sample in common["samples"]:
        ia = left["triangles"][sample["a_face"]]
        ib = right["triangles"][sample["b_face"]]
        for u, v in zip(sample["a_shape"], sample["b_shape"]):
            pa = fsum(a["opd_m"][i]*w for i, w in zip(ia, u))
            pb = fsum(b["opd_m"][i]*w for i, w in zip(ib, v))
            points.append([fsum(left["nodes_m"][i][j]*w for i, w in zip(ia, u)) for j in range(3)])
            weights.append(sample["weight_m2"])
            displacements.append([0, 0, (pa-pb)/2])
    wave = run(dict(task="wavefront", source="nonmatching synthetic grids", frame="bench",
                    wavelength_nm=633, points_m=points, area_m2=weights,
                    displacement_m=displacements))["result"]
    assert abs(hypot(wave["piston_m"], wave["piston_removed"]["rms_m"])-difference["rms_m"]) < 1e-23
    assert abs(wave["plane_removed"]["rms_m"]-difference["plane_removed_rms_m"]) < 1e-23
    # Independent, sampled phasor variance. No 1-minus-power subtraction.
    phasors = [complex(-2*sin(2*pi*d[2]/633e-9)**2, sin(4*pi*d[2]/633e-9)) for d in displacements]
    mean = sum(w*z for w, z in zip(weights, phasors))/fsum(weights)
    variance = fsum(w*abs(z-mean)**2 for w, z in zip(weights, phasors))/fsum(weights)
    response = report["coherent"]
    assert isclose(variance, response["loss"], rel_tol=1e-9)
    assert abs(mean+1-complex(*response["amplitude"])) < 1e-14
    print("3 vs 4 at 633 nm", response, "sampled loss", variance)
    print("3 vs 4, overlap m2", report["common_m2"], "OPD difference", difference)


def coherent():
    # Unit-wavelength arithmetic control. Separable square ramp with
    # opposite triangulations, including repeated and nearly equal nodes.
    from cmath import exp
    a = dict(nodes_m=[[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]],
             triangles=[[0, 1, 2], [0, 2, 3]], observe=list(range(4)), opd_m=[0]*4)
    b = dict(a, triangles=[[0, 1, 3], [1, 3, 2]])
    def ramp(x, y, p):
        opd = [p, p+x, p+x+y, p+y]
        return pupil_difference(dict(a, opd_m=opd), b, wavelength_nm=1e9)["coherent"]
    def sinc(x):
        return sin(pi*x)/(pi*x) if x else 1
    for x, y in ((0, 0), (0, .5), (.125, 0), (.1250001, 0), (1.75, 1e-13), (31.25, -.5)):
        result = ramp(x, y, .25)
        expected = exp(1j*pi*(x+y+.5))*sinc(x)*sinc(y)
        assert abs(complex(*result["amplitude"])-expected) < 1e-14
    assert ramp(1, 0, 0)["near_null"]
    assert ramp(0, .5, 2**32+.25)["amplitude"] == ramp(0, .5, .25)["amplitude"]
    tiny = ramp(1e-11, 0, 0)
    assert tiny["power"] == 1 and isclose(tiny["loss"], (pi*1e-11)**2/3, rel_tol=1e-12)
    clipped = dict(b, nodes_m=[[x+.5, y, z] for x, y, z in b["nodes_m"]])
    half = pupil_difference(a, clipped, wavelength_nm=633)["coherent"]
    assert half["power"] == 1 and half["coupled_fraction"] == .25


def face_weights():
    # Different diagonals. Each face of A overlaps each face of B in
    # a quarter square. Their amplitude patterns are [1,3] and [2,1].
    a = dict(nodes_m=[[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]],
             triangles=[[0, 1, 2], [0, 2, 3]], observe=list(range(4)), opd_m=[0]*4)
    b = dict(a, triangles=[[0, 1, 3], [1, 3, 2]])
    def evaluate(other, left, right):
        return pupil_difference(a, other, wavelength_nm=633,
                                irradiance_a_W_m2=left, irradiance_b_W_m2=right)
    for scale in (1, 1e-9):
        response = evaluate(b, [1, 9], [4*scale, scale])
        assert isclose(response["a"]["power_W"], 5)
        assert isclose(response["b"]["power_W"], 2.5*scale)
        assert isclose(response["coherent"]["coupled_fraction"], 9/12.5)
    half = evaluate(dict(a, triangles=[[0, 1, 2]]), [1, 9], [1])
    assert half["a"]["uncovered_W"] == 4.5
    assert isclose(half["coherent"]["mode_factor"], .1)
    dark = evaluate(a, [0, 1], [1, 0])
    assert dark["status"] == "full"
    assert dark["coherent"]["coupled_fraction"] == 0 and dark["coherent"]["loss"] is None
    eps = 2**-32
    tiny = evaluate(a, [1+eps, 1-eps], [1, 1])["coherent"]
    assert tiny["coupled_fraction"] == 1
    assert isclose(tiny["total_loss"], eps**2/4, rel_tol=1e-12)
    for invalid in ([0, 0], [1, -1], [1], None):
        try:
            evaluate(a, invalid, [1, 1])
        except ValueError:
            continue
        raise AssertionError("invalid illumination")


def illumination(run, n, model, diagonal, expected):
    # Fixed 2 W pump, source shape independently changed in a weak
    # 1 nW probe. The receiver is flat on a separate one-brick mesh.
    uniform = [.5]*4
    patches, args = fixture(n, uniform)
    loads = film_loads(source="synthetic uniform control", patches=patches, run=run)
    baseline = film_probe(loads, **args, run=run)
    _, receiver = fixture(1)
    flat = dict(nodes_m=receiver["structure"]["nodes_m"], triangles=receiver["triangles"],
                observe=receiver["observe"], opd_m=[0]*len(receiver["observe"]))
    def intensity(powers, count):
        return [p*5e-10/L**2 for p in powers for _ in range(2*count*count)]
    rule = pupil_rule(nodes_m=model["structure"]["nodes_m"], triangles=model["triangles"])
    results = []
    for solution, watts in ((baseline, uniform), (diagonal, POWERS)):
        source = dict(nodes_m=model["structure"]["nodes_m"], triangles=model["triangles"],
                      observe=model["observe"], opd_m=solution["wavefront"]["joint"]["opd_m"])
        # Independently total both mapped loads at each tile.
        count = (n+1)**3
        for j, p in enumerate(watts):
            section = slice(j*count, (j+1)*count)
            q = solution["power_projection"]["nodal_power_W"][section]
            f = solution["force_projection"]["loads_N"][section]
            assert isclose(fsum(q), p/2, rel_tol=1e-12)
            assert isclose(fsum(v[2] for v in f), 1.5*p/299792458, rel_tol=1e-12)
        paths = triangle_pupil(**source, points_m=rule["points_m"])["sample_opd_m"]
        row = []
        for incident, receive in ((uniform, uniform), (POWERS, POWERS), (POWERS, uniform)):
            response = pupil_difference(source, flat, wavelength_nm=633,
                                        irradiance_a_W_m2=intensity(incident, n),
                                        irradiance_b_W_m2=intensity(receive, 1))
            assert response["status"] == "full"
            assert isclose(response["a"]["power_W"], 1e-9, rel_tol=1e-12)
            mode = response["coherent"]
            # Independent physical-area quadrature. Each tile contains
            # the same number of equal-area nodes in this rule.
            weight = [sqrt(x*y)/2 for x, y in zip(incident, receive)]
            assert isclose(mode["mode_factor"], fsum(weight)**2, rel_tol=1e-13)
            assert abs(mode["total_loss"]+mode["coupled_fraction"]-1) < 1e-14
            samples = [w for w in weight for _ in range(6*n*n)]
            z = [complex(-2*sin(pi*d/633e-9)**2, sin(2*pi*d/633e-9)) for d in paths]
            mean = sum(w*a for w, a in zip(samples, z))/fsum(samples)
            loss = fsum(w*abs(a-mean)**2 for w, a in zip(samples, z))/fsum(samples)
            assert isclose(loss, mode["loss"], rel_tol=1e-7)
            row.append(mode)
        results.append(row)
        print(n, "pump", watts, "matched U,D losses", row[0]["loss"], row[1]["loss"],
              "fixed U receiver D input fraction", row[2]["coupled_fraction"])
    # The continuum checkerboard has just two phases. Keeping the
    # matched receiver changes the relative phasor weights to 3:1.
    ideal = sin(pi*.5*expected/633e-9)**2
    return [results[i][j]["loss"]-target for i, j, target in
            ((0, 0, 0), (0, 1, 0), (1, 0, ideal), (1, 1, .75*ideal))]


if __name__ == "__main__":
    face_weights()
    coherent()
    crossed()
    crease()
    # Opaque-limit normal-incidence reflectance |(1-n)/(1+n)|² = 1/2.
    # For a 1 W tile, area-averaged double-pass OPD. Positive is into the support.
    expected = dict(heat=-ALPHA*.5/K, force=2*1.5/(299792458*L*E))
    expected["joint"] = expected["heat"]+expected["force"]
    assert expected["heat"] < 0 < expected["joint"] < expected["force"]
    _, finest = fixture(4)
    common = pupil_rule(nodes_m=finest["structure"]["nodes_m"], triangles=finest["triangles"])
    previous = None
    with session() as run:
        for n in (1, 2, 4):
            patches, args = fixture(n)
            loads = film_loads(source="synthetic checkerboard", patches=patches, run=run)
            report = film_probe(loads, **args, run=run)
            assert isclose(report["power_projection"]["mapped_W"], 1., rel_tol=1e-12)
            assert abs(report["balance_W"]) < 1e-11
            assert report["opd_closure_m"] < 1e-22
            assert hypot(*report["joint_reaction_N"][:2]) < 1e-20
            assert isclose(report["joint_reaction_N"][2], -3/299792458, rel_tol=1e-11)
            # Virtual affine axial displacement makes the discrete area mean
            # exact, even when individual linear tetrahedra miss the curvature.
            rms = {}
            for name, wave in report["wavefront"].items():
                count = (n+1)**2
                means = [fsum(w*x for w, x in zip(args["area_m2"][i:i+count], wave["opd_m"][i:i+count]))/L**2
                         for i in range(0, 4*count, count)]
                assert max(abs(v-expected[name]*p) for v, p in zip(means, POWERS)) < 1e-21
                rms[name] = wave["plane_removed"]["rms_m"]
                print(n, name, "bright-dark OPD m", means[0]-means[1], "sampled RMS m", rms[name])
            cross = report["plane_removed_cross_m2"]
            assert cross < 0
            assert abs(rms["joint"]**2-rms["heat"]**2-rms["force"]**2-cross) < 1e-31
            error = abs(rms["joint"]-.25*expected["joint"])
            q, f, distance, paths, change = separate(
                run, args, report["wavefront"]["joint"], common, expected["joint"], previous)
            assert abs(q+f-error) < 1e-23
            assert distance > error
            if previous is not None:
                assert abs(last-distance) <= change <= last+distance
            last = distance
            print(n, "integration bias m", q, "field bias m", f,
                  "field distance m", distance, "change m", change)
            previous = paths
            if n in (2, 4):
                err = illumination(run, n, args, report, expected["joint"])
                print(n, "continuum loss differences", err)
                if n == 2:
                    earlier = err
                else:
                    assert all(abs(x) < abs(y) for x, y in zip(err, earlier))
            if n == 1:
                assert q > f > 0
                coarse = error
                assert coarse > 4e-12
            if n == 4:
                assert 0 < q < f and distance > 10*error
                assert error < coarse/50
                assert error > 1e-14

        nonmatching(run, args, report, expected["joint"])
        for wrong in (dict(loads, target_normals=[[0, 0, 1]]*len(patches)),
                      dict(loads, force=dict(loads["force"], source="different exposure"))):
            try:
                film_probe(wrong, **args, run=run)
            except ValueError as exc:
                assert "coverage" in str(exc) or "provenance" in str(exc)
            else:
                raise AssertionError("accepted mismatched orientation or source")
