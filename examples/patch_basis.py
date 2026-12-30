"""Independent spatial basis test for the eight fixed strip loads."""
from fractions import Fraction as Q
from os_photonics.patch_basis import patch_basis
from patch_observable import guided_model, rectangle
from patch_influence import observation, WIDTHS


def control():
    square = rectangle(0, 1)
    sensor = dict(square, source="unrestricted", unit="K", heat_per_W=[0]*4,
                  force_per_N=[[0]*3]*4)
    row = dict(source="uniform", footprint=square, flux_W_m2=[1]*4, traction_Pa=[[0]*3]*4)
    observations = [dict(row, interval=p) for p in ([0, 1], [2, 3], [5, 7])]
    args = dict(sensitivity=sensor, observations=observations)
    assert patch_basis(**args, max_subsets=2)["status"] == "unresolved"
    result = patch_basis(**args, max_subsets=3)
    assert result["minimum_expansion"] == [2, 2] and result["rank"] == 1
    # A zero load requires an interval containing zero regardless of the basis.
    zero = dict(row, flux_W_m2=[0]*4, interval=[-2, -1])
    assert patch_basis(sensitivity=sensor, observations=[zero], max_subsets=1)["minimum_expansion"] == [1, 1]


def geometry(n):
    model, _, _, _ = guided_model(None, n)
    nodes, top = model["structure"]["nodes_m"], model["observe"]
    index = {v: i for i, v in enumerate(top)}
    return dict(unit="m", source="unrestricted guided influences", frame="bench",
                nodes_m=[nodes[i] for i in top],
                triangles=[[index[v] for v in t] for t in model["triangles"]],
                heat_per_W=[0]*len(top), force_per_N=[[0]*3]*len(top))


def study():
    rows = [observation(w) for w in (*WIDTHS, .125, .25, .375, .5, .75, .875)]
    for n in (2, 4, 8):
        result = patch_basis(sensitivity=geometry(n), observations=rows, max_subsets=28)
        print(n, result, flush=True)
        if n == 2:
            assert result["rank"] == 5 and result["status"] == "incompatible"
            weights = list(map(int, result["separator_integer_strings"]))
            low = sum(min(w*Q(t) for t in obs["interval"]) for w, obs in zip(weights, rows))
            high = sum(max(w*Q(t) for t in obs["interval"]) for w, obs in zip(weights, rows))
            gap = max(low, -high)/sum(map(abs, weights))
            assert result["minimum_expansion"][0] <= gap <= result["minimum_expansion"][1]
            assert .2849e-12 < gap < .285e-12
            # On each side of x=L/2 an integrated linear triangle sensor
            # gives a cubic with continuous first derivative at the join.
            widths = [Q(v["footprint"]["nodes_m"][1][0]) for v in rows]
            knot = Q(geometry(n)["nodes_m"][1][0])
            for x, degrees in ((widths, (1, 2, 3)), ([max(0, t-knot) for t in widths], (2, 3))):
                for degree in degrees:
                    assert sum(w*t**degree for w, t in zip(weights, x)) == 0
        else:
            assert result["rank"] == 8 and result["status"] == "expressible"


if __name__ == "__main__":
    control()
    study()
