"""Two-spot association at each common D510 depth. #7 8236023272."""
from itertools import product
import json
import numpy as np
from os_photonics.common_plate import response
from os_photonics.plate_coupling import compare
from plate_space import prepare


def study():
    pairs = list(zip(prepare(64,8,[1]*3),prepare(64,8,[0]*3)))
    depths = np.arange(500000,500101,10)
    values = np.array([[response(line,depths)[0] for line in pair] for pair in pairs])
    shares = []
    for ticks in product(range(11), repeat=3):
        if sum(ticks) == 15:
            f = np.array(ticks)[:,None]/10
            v = values[:,0]*f+values[:,1]*(1-f)
            shares.append(v[0]/v.sum(0))
    for n in (128,2048):
        for locked in (True,False):
            bands = [[1,1],[.5,.5],[0,0]] if locked else [[0,1]]*3
            r = compare(pairs=pairs, powers=[1]*3, left_power=1.5, left_bounds=bands,
                        thickness_nm=[500000,500100], panels=n, ceiling=.08)
            if not locked:
                index = np.minimum(n-1, (depths-500000)*n//100)
                assert (r["lower"].min(0)[index] <= np.min(shares,0)).all()
                assert (r["upper"].max(0)[index] >= np.max(shares,0)).all()
            widths = np.diff(r["depths_nm"])
            lengths = {key:widths[r[key]].sum() for key in
                       ("all_within","all_above","opposite","unresolved")}
            assert sum(lengths.values()) == 100
            yield dict(panels=n, locked=locked, lengths_nm=lengths,
                       assignments=[[float(x) for x in row] for row in r["assignments"]],
                       within=r["within_index"].tolist(), above=r["above_index"].tolist())


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row, allow_nan=False))
