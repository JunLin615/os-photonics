"""Show quadrature sensitivity for symmetric and asymmetric contrasts."""
import json
from os_photonics.guided_gate_contrast import search_csv
from os_photonics.guided_trace_csv import HEADER


if __name__ == "__main__":
    for data in ("-1000000000,250000000,0,1000000,0\n0,2000000000,0,1500001,0\n1000000000,250000000,0,1000000,0",
                 "-1000000000,250000000,0,1500000,0\n0,2000000000,0,1375001,0\n1000000000,500000000,0,500000,0"):
        for pieces in (1, 2, 4, 8, 13):
            case = dict(gates_csv=HEADER+"\n"+data, gain=[1, 1], offset_W=[0, 0], slew_W_s=1, pieces=pieces)
            print(json.dumps(dict(case=case, result=search_csv(**case))))
