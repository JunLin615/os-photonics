"""Held depths and common allocation with independent transfer errors. #7 8236352491."""
from fractions import Fraction as F
import json
from escape_allocation import sample
from strip_y import LINES
from os_photonics.spot_shift import allocation


def analyze(fit,held):
    w = [F(str(eta))*line for line,a,p,l,eta in LINES]

    def solve(rows,e):
        return allocation(cases=[row["pairs"] for row in rows], weights=w, ceiling=".08",
                          signal_floor=".70", error=e)

    def replay(row,solution,e):
        y = []
        for i,((a,b),f) in enumerate(zip(row["pairs"],solution["left"])):
            def edge(x):
                return min(F(1),F(x)+e) if i == 0 else max(F(0),F(x)-e)
            y.append(f*edge(a)+(1-f)*edge(b))
        share = y[0]*w[0]/sum(p*k for p,k in zip(y,w))
        signal = sum(y[1:])/2
        return dict(share=float(share),signal=float(signal),depth_nm=row["depth_nm"],
                    rotate=row["rotate"],within=share <= F(".08")+F("1e-14")
                    and signal >= F(".70")-F("1e-14"))

    nominal = solve(fit,0)
    yield dict(stage="held",result=nominal,replay=[replay(row,nominal,0) for row in held])
    for e in map(F,("0",".00001",".001",".01")):
        result = solve(fit+held,e)
        checks = []
        if result["status"] == "computed":
            checks = [replay(row,result,e) for row in fit+held]
            assert all(row["within"] for row in checks)
        yield dict(stage="joint",error=e,result=result,replay=checks)


if __name__ == "__main__":
    fit = sample((500381.3,500000.,500100.))
    held = sample((499650.,500050.,500375.,500425.))
    for row in analyze(fit,held):
        print(json.dumps(row,allow_nan=False,default=str))
