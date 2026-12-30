"""A hidden unit input seen through a fixed swap. #7 8238147165."""
import json
from fractions import Fraction as F
import numpy as np
from flint import ctx
from delay_alias import study as calibrations
from os_photonics.port_exclusion import exclude as baseline
from os_photonics.delay_links import exclude


def study():
    for record in calibrations():
        t = F(record["truth_ps"])
        nearest = min(record["branches"], key=lambda b:abs(F(b["witness_s"])))
        change = np.exp(2j*np.pi*float(t*F(".23")))
        for reverse in (False, True):
            port = dict(incident=[[0,0],[0,0]], outgoing=[[1,-change if reverse else change],[0,0]],
                        input_radius=[0,0], output_radius=[0,0], margin=1e-10, modes=[],
                        hidden_input=[1,1], frequency_Hz=[193e12,193.23e12], slope_per_Hz=0.)
            def linked(data):
                return exclude(calibration=data,parent=0,child=1,port=port)
            full = linked(record)
            if not reverse:
                assert full["status"] == "unresolved"
            yield dict(truth_ps=str(t), held=record["held"], reverse=reverse,
                       count=record["count"], independent=baseline(**port)["status"],
                       all_aliases=full["status"], nearest=linked(dict(record,branches=[nearest]))["status"],
                       max_radius=max(row["radius"] for row in full["cases"]))


if __name__ == "__main__":
    with ctx.workprec(112):
        for row in study():
            print(json.dumps(row,allow_nan=False))
