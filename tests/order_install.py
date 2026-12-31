"""Run the installed optional interfaces with and without third-party packages."""
import json
import subprocess
import sys
from pathlib import Path
import os_photonics
from os_photonics.utilities import guide

for name in ("rcwa","order_bank"):
    example = guide(name)["example"]
    code = """
import json,sys,importlib,subprocess
sys.path.insert(0,sys.argv[1])
name = "os_photonics."+sys.argv[2]
request = json.load(sys.stdin)
result = importlib.import_module(name).solve(**request)
actual = subprocess.check_output([sys.executable, "-I", "-S", "-c",
    'import sys,runpy;sys.path.insert(0,sys.argv[1]);runpy.run_module(sys.argv[2],run_name="__main__")',
    sys.argv[1],name],input=json.dumps(request),text=True)
assert json.loads(actual)==result
print(name,result['status'])
assert result['status']==('missing_dependency' if name.endswith('rcwa') else 'within_tolerance')
"""
    subprocess.run([sys.executable,"-I","-S","-c",code,
                    str(Path(os_photonics.__file__).resolve().parents[1]),name],
                   input=json.dumps(example),text=True,check=True)
