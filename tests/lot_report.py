"""Export the original lot decision, acquisition gaps and held currents offline."""
import csv
import io
import json
import os
import subprocess
import sys
from math import isclose
from os_photonics.lot_report import rows, export_csv
from os_photonics.study import record
from os_photonics.utilities import guide

job = guide("coating_manifest")["example"]
job["shared_gain"] = dict(source="synthetic", interval=[.9, 1.4])
job["manifest"] = job["manifest"].replace("C,c1", '"C,三",c1')
saved = record(dict(utility="coating_manifest", arguments=job), source="synthetic")
for view in ("units", "currents"):
    actual = subprocess.check_output([sys.executable, "-I", "-m", "os_photonics.lot_report",
                                      "--view", view], input=json.dumps(saved).encode(),
                                     env=dict(os.environ, PATH=""))
    assert actual.decode() == export_csv(saved, view=view)
data = list(csv.DictReader(io.StringIO(export_csv(saved))))
assert len(data) == 3 and data[2]["unit"] == "C,三"
assert [json.loads(row["pending_exposures"]) for row in data] == [[], ["pump"], ["pump"]]
assert json.loads(data[2]["pending_spectra"]) == ["c1"]
assert data[0]["status"] == "unresolved" and data[0]["nominal_status"] == "pass"
a,b = rows(saved, view="currents")
assert a["observed_A"] == .00064 and b["observed_A"] is None
assert isclose(a["predicted_low_A"], .00064*.9)
assert isclose(a["predicted_high_A"], .00064*1.4)
assert a["nominal_agreement"] == "pass" and b["nominal_agreement"] is None
