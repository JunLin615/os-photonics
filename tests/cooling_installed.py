"""Replay the installed offline utility through stdin and Python."""
import json
from subprocess import check_output
import sys
from os_photonics.cooling_receiver import solve
from os_photonics.utilities import guide

cmd = [sys.executable, "-I", "-m"]
name = "cooling_receiver"
payload = check_output(cmd+["os_photonics", "--python-example", name])
request = json.loads(payload)
assert guide(name)["example"] == request
actual = json.loads(check_output(cmd+["os_photonics."+name], input=payload))
assert solve(**request) == actual
assert len(actual["gates"]) == 3
for gate in actual["gates"]:
    assert min(gate["response_K"]) > max(gate["tail_K"]) > 0
