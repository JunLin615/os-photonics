"""Adjacent-grid transfer on the paired voxel study. #1110 comment 8234497777."""
from fractions import Fraction
import json
import sys
from jones_paired_transfer import key, SHIFT


def ratio(rows, i):
    result = 0
    for row in rows:
        error = max(abs(Fraction(v[i])) for v in row["residual"])
        change = Fraction(row["grid_change"][i])
        if not change and error:
            return None
        if change:
            result = max(result, error/change)
    return result


def compare(rows, method):
    def select(radius, wave):
        data = [r for r in rows if r["method"] == method and r["n"] in (7, 8)
                and (r["radius_nm"], r["wavelength_nm"]) == (radius, wave)]
        if len(data) != 48 or len(set(map(key, data))) != 48:
            raise ValueError("expected 48 paired adjacent grids")
        return data

    train, held = select(142.08, 532), select(161, 488)
    if set(map(key, train)) != set(map(key, held)):
        raise ValueError("unpaired cases")
    factors = [ratio(train, i) for i in range(4)]
    for model, gains in (("unit", [1]*4), ("trained", factors)):
        for row in held:
            covered, signs, budgets = [], [], []
            for i, gain in enumerate(gains):
                if gain is None:
                    covered.append(None)
                    signs.append(0)
                    budgets.append(None)
                    continue
                budget = gain*Fraction(row["grid_change"][i])
                budgets.append(float(budget))
                covered.append(max(abs(Fraction(v[i])) for v in row["residual"]) <= budget)
                low, high = [Fraction(v[i]) for v in row["pred"]]
                floor = budget+Fraction(float(SHIFT[i]))
                signs.append(0 if not row["resolved"][i] else int(low > floor)-int(high < -floor))
            yield dict(row, model=model, gains=[None if g is None else str(g) for g in gains],
                       budget=budgets, covered=covered, budget_sign=signs)


if __name__ == "__main__":
    records = list(map(json.loads, sys.stdin))
    for method in ("direct", "radial", "hybrid", "mirror"):
        for item in compare(records, method):
            print(json.dumps(item, allow_nan=False))
