"""Installed minimum, synthetic stack. Exercise uneven pages and exact replay."""
from pathlib import Path
import json
import subprocess
import sys
from tempfile import TemporaryDirectory
from os_photonics import result_pages, solve, workflow


def rays(n):
    for i in range(n):
        yield dict(band="blue" if i%2 else "red", power_W=(i+1)/n**2,
                   polarization="sp"[i%2], wavelength_nm=480+i%150, angle_deg=i%60,
                   point_m=[i*1e-6, 0, 1e-3])


def fails(fn):
    try:
        fn()
    except (ValueError, FileExistsError):
        return
    raise AssertionError("accepted")


header = dict(stack=dict(substrate_n=1.5, layers=[dict(n=[2,.1], thickness_nm=60)]),
              source="synthetic")
n = 513
job = dict(header, rays=list(rays(n)))
whole = solve(dict(task="beam", **job))["result"]
paths = [["bands"], ["balance_error_W"], ["centroid_m"], ["heat","total_W"],
         ["heat","points_m",128,0], ["heat","power_W",512], ["samples",0],
         ["samples",127,"fields",0,"A"], ["samples",128,"R"]]
outputs = [{"$result":["b"]+path} for path in paths]
step = dict(id="b", call="kernel.beam", arguments=job)
regular = workflow.solve(steps=[step], outputs=outputs)["results"]
paged = dict(steps=[dict(step,page_size=128)], outputs=outputs, select_spool=True,
             spool_bytes=10000)
result = workflow.solve(**paged)
assert regular == result["results"]
fails(lambda: workflow.solve(**dict(paged, spool_bytes=result["peak_spool_bytes"]-1)))
fails(lambda: workflow.solve(**dict(paged, outputs={"$result":["b","samples",n]})))

with TemporaryDirectory() as directory:
    root = Path(directory)/"beam"
    def inputs():
        for i, ray in enumerate(rays(n)):
            if i == 128:
                assert (root/"0.result").exists() and not (root/"manifest.json").exists()
            yield ray
    stats = result_pages.write(root, **header, rays=inputs())
    assert stats["summary"]["bands"] == whole["bands"]
    assert stats["summary"]["centroid_m"] == whole["centroid_m"]
    assert result_pages.replay(root,0,n) == dict(pages=5,changed=[],summary_matches=True)
    fails(lambda: result_pages.write(root, **header, rays=rays(1)))
    small = root/"small"
    fails(lambda: result_pages.write(small, **header, rays=rays(n), max_bytes=stats["bytes"]-1))
    assert not (small/"manifest.json").exists()
    (root/"0.result").write_bytes(b"bad")
    fails(lambda: list(result_pages.read(root)))
    assert result_pages.replay(root,255,2) == dict(pages=2,changed=[],summary_matches=None)
    cmd = [sys.executable, "-BI", "-m", "os_photonics.result_pages"]
    lines = subprocess.check_output(cmd+["read",str(root),"--first","255","--count","2"])
    assert [json.loads(x)["sample"] for x in lines.splitlines()] == whole["samples"][255:257]
    target = str(root/"cli")
    payload = "\n".join(map(json.dumps,[dict(header,page_size=2), *rays(3)]))
    subprocess.run(cmd+["write",target],input=payload,text=True,check=True)
    assert json.loads(subprocess.check_output(cmd+["replay",target,"--count","3"]))["summary_matches"]
    print(stats["bytes"],result["peak_spool_bytes"],whole["balance_error_W"])
