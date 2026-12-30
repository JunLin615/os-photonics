"""Read third_mode.py JSON lines. #1110 comment 8228131685."""
import json
import sys
import numpy as np
from os_photonics.modal_budget import decompose
from third_mode import W


def array(values):
    return np.asarray(values)@np.array([1, 1j])


def budget(row):
    rows = row["rows"]
    ref = array(row["ref_nm"])
    names = ("direct", "reverse", "first", "second", "both", "sphere")
    values = [array(rows[k]["residual_nm"])+ref for k in names]
    result = decompose(reference=ref, weights=W, direct=values[0], reverse=values[1],
                       first=values[2], second=values[3], both=values[4], integrated=values[5])
    np.testing.assert_allclose(result["total"], rows["direct"]["error"], rtol=1e-10)
    result["controls"] = {k: {key: value for key, value in v.items() if key != "residual_nm"}
                          for k, v in rows.items()}
    result.update({k: row[k] for k in ("axis", "n", "sign", "d", "m")})
    return result


if __name__ == "__main__":
    for line in sys.stdin:
        print(json.dumps(budget(json.loads(line)), allow_nan=False))
