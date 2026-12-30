"""Paired support versus component boxes. #1110 comment 8238071522."""
import json
from jones_frames import BASE, HELD, N, material, models, profile, reference, tables, trial


def compare(expansions, grids, independent, control):
    args = expansions, grids, independent, control
    for plain, pair in zip(trial(*args), trial(*args, pair_support=True)):
        for key in ("ref", "truth", "green", "shell", "phases_rad", "search_rad"):
            assert plain[key] == pair[key]
        yield dict(pair, original_splits=plain["splits"], original_checked=plain["checked"],
                   original_lower=plain["lower"], original_direct_upper=plain["direct_upper"],
                   overlap=max(plain["lower"], pair["lower"]) <=
                   min(plain["direct_upper"], pair["direct_upper"]))


if __name__ == "__main__":
    control = reference(BASE, lambda p: N+HELD[0]*(material(p)-N), start=1)
    independent = reference(BASE, profile, start=1)
    for row in compare(list(models()), list(tables()), independent, control):
        print(json.dumps(row, allow_nan=False), flush=True)
