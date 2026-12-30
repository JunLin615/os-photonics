"""Tolerance against arbitrary assignment perturbations. #7 8236079094."""
from fractions import Fraction as F
import json
from os_photonics.plate_budget import budget
from os_photonics.plate_coupling import mix
from os_photonics.common_plate import response
from plate_space import prepare


def study():
    pairs = list(zip(prepare(64,8,[1]*3),prepare(64,8,[0]*3)))
    nominal = [0,.5,1]
    for thickness in ([500000,500100],[499500,500500]):
        for n in (128,2048):
            r = budget(pairs=pairs,powers=[1]*3,nominal=nominal,thickness_nm=thickness,
                       panels=n,ceiling=.08,steps=24)
            if r["status"] == "bounded":
                for key in ("safe","violation"):
                    item = r[key]
                    x = list(map(F,item["left"]))
                    assert sum(x) == F(3,2) and min(x) >= 0 and max(x) <= 1
                    assert max(abs(v-F(t)) for v,t in zip(x,nominal)) <= F(item["radius"])
                    counts = [response(mix(pair,v),[item["depth_nm"]])[0][0]
                              for pair,v in zip(pairs,x)]
                    share = counts[0]/sum(counts)
                    assert (share > .08) == (key == "violation")
                    item["node_share"] = share
            yield dict(thickness_nm=thickness,panels=n,**r)


if __name__ == "__main__":
    for row in study():
        print(json.dumps(row,allow_nan=False))
