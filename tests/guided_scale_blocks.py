"""Exact coverage of the independent thermal-scale rectangle."""
from fractions import Fraction
from flint import ctx, arb
from os_photonics.guided_scale_band import scaled_band, partition


def run():
    for freq in (".04", ".09"):
        args = dict(segments=32, steps=12, radius_ppm=5000)
        direct = scaled_band(freq, **args, tied=False)
        whole = partition(freq, pieces=1, **args)
        assert direct["status"] == whole["status"]
        assert direct["limit_cycles"] == whole["limit_cycles"]
        split = partition(freq, pieces=4, **args)
        edges = list(map(Fraction, split["chi_edges"]))
        assert edges == [Fraction(398+j, 400) for j in range(5)]
        for j, block in enumerate(split["blocks"]):
            assert arb(block["minimum_gain"]).overlaps(arb(400)/(399+j))
            assert arb(block["minimum_speed"]).overlaps(arb(398+j)/402)
        if split["status"] == "exit":
            assert split["excluded"] == 4
            assert Fraction(split["limit_cycles"]) == max(Fraction(b["limit_cycles"]) for b in split["blocks"])
        else:
            assert split["limit_cycles"] is None
    try:
        partition(".08", radius_ppm=5000, pieces=False)
    except ValueError:
        return
    raise AssertionError("invalid partition accepted")


if __name__ == "__main__":
    with ctx.workprec(96):
        run()
