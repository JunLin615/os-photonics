"""Independent open-frequency solves can persist the full complex receiver maps."""
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from os_photonics import result_pages, yee_current

job = dict(yee_current.example(), method="open", fields=True)
whole = yee_current.solve(**job)
waves = job.pop("wavelengths_nm")
cmd = [sys.executable, "-BI", "-m", "os_photonics.result_pages"]
with TemporaryDirectory() as tmp:
    path = str(Path(tmp)/"lines")
    payload = "\n".join(map(json.dumps,[dict(current=job,page_size=1),*waves]))
    result = json.loads(subprocess.check_output(cmd+["write",path],input=payload,text=True))
    assert result["summary"]["statuses"] == {"computed":2,"outside_common_band":1}
    assert [x["line"] for x in result_pages.read(path,0,3)] == whole["lines"]
    assert result_pages.replay(path,1,1) == dict(pages=1,changed=[],summary_matches=None)
    print(result)
    try:
        result_pages.write(path+"bad",current=job,wavelengths_nm=[450,450],page_size=1)
    except ValueError as exc:
        assert "increasing" in str(exc)
    else:
        raise AssertionError("duplicate across page boundary")
