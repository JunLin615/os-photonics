"""Synthetic checkerboard supports, with area-mean analytical displacements."""
from math import fsum, hypot, isclose
from os_physics import solve
from os_photonics import session
from os_photonics.film_loads import film_loads
from os_photonics.film_probe import film_probe


L = 1e-4
K = 100.
E = 1e6
ALPHA = 1.5e-8
POWERS = [.75, .25, .25, .75]


def fixture(n):
    nodes, cells, faces, bath, patches, groups = [], [], [], [], [], []
    for j, watts in enumerate(POWERS):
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


if __name__ == "__main__":
    # Opaque-limit normal-incidence reflectance |(1-n)/(1+n)|² = 1/2.
    # For a 1 W tile, area-averaged double-pass OPD. Positive is into the support.
    expected = dict(heat=-ALPHA*.5/K, force=2*1.5/(299792458*L*E))
    expected["joint"] = expected["heat"]+expected["force"]
    assert expected["heat"] < 0 < expected["joint"] < expected["force"]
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
            if n == 1:
                coarse = error
                assert coarse > 4e-12
            if n == 4:
                assert error < coarse/50
                assert error > 1e-14

        for wrong in (dict(loads, target_normals=[[0, 0, 1]]*len(patches)),
                      dict(loads, force=dict(loads["force"], source="different exposure"))):
            try:
                film_probe(wrong, **args, run=run)
            except ValueError as exc:
                assert "coverage" in str(exc) or "provenance" in str(exc)
            else:
                raise AssertionError("accepted mismatched orientation or source")
