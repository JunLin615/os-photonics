"""Stdlib import and CLI, synthetic logs only."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from os_photonics.film_readings import ingest

plan = [dict(id="a", split="hot", receiver="R"), dict(id="b", split="blind", receiver="T")]
args = dict(plan=plan, source="synthetic log", permission="synthetic example", kind="synthetic")
log = ("\ufeffid,acquisition,receiver,clock_s,current_A,half_width_A\r\n"
       'b,"run,2",T,2,1e-6,2e-6\r\n'
       "a,run1,R,1,-1e-6,0\r\n")
rows = ingest(csv_text=log, **args)
assert [r["id"] for r in rows] == ["a", "b"]
assert rows[0]["interval_A"] == [-1e-6]*2 and rows[0]["end_line"] == 3
assert rows[1]["interval_A"] == [-1e-6, 3e-6] and rows[1]["split"] == "blind"
with TemporaryDirectory() as d:
    path = Path(d)/"log.csv"
    path.write_bytes(log.encode())
    output = subprocess.check_output([sys.executable, "-BI", "-m", "os_photonics.film_readings", str(path)],
                                     input=json.dumps(args).encode())
    assert rows == json.loads(output)
    assert all(r["csv_sha256"] == sha256(path.read_bytes()).hexdigest() for r in rows)

for bad, settings in [(log.replace("run,2", "run1"), args), (log.replace("T", "R"), args),
                      (log.replace("2e-6", "inf"), args), (log.replace("2e-6", "-1"), args),
                      (log.replace("clock_s", "split"), args), (log, dict(args, permission="")),
                      (log, dict(args, plan=plan[:1])),
                      (log, dict(args, plan=[dict(plan[0], interval_A=[0, 1]), plan[1]]))]:
    try:
        ingest(csv_text=bad, **settings)
    except ValueError:
        pass
    else:
        raise AssertionError("invalid log accepted")
print("Synthetic gated CSV, original bytes and role checks passed")
