from pathlib import Path
from tempfile import TemporaryDirectory
from os_photonics import archive
from os_photonics.camera_csv import load, parse, CALIBRATION
from os_photonics.aperture_camera import solve
from os_photonics.utilities import guide

case = guide("aperture_camera")["example"]
case["criterion"] = dict(holdout_ids=["blind"], max_chi2=4)
expected = solve(**case)
cal = case["calibration"]
values = [cal.pop(k)[0][0] for k in CALIBRATION]
cal.update(shape=[1,1], csv_text="row,column,"+",".join(CALIBRATION)+"\n0,0,"+
           ",".join(map(str, values))+"\n")
obs = case["observations"][0]
obs.pop("raw_DN")
with TemporaryDirectory() as tmp:
    filename = Path(tmp)/"frame.csv"
    raw = b"\xef\xbb\xbfrow,column,raw_DN\r\n0,0,80\r\n"
    filename.write_bytes(raw)
    obs.update(shape=[1,1], csv_text=load(filename))
    target = Path(tmp)/"archive.zip"
    entry = dict(id="single", request=dict(utility="aperture_camera", arguments=case))
    archive.write(target, [entry], source="synthetic")
    record = archive.read(target, "single")
    assert record["input"]["arguments"]["observations"][0]["csv_text"].encode() == raw
    assert record["result"]["comparison"] == expected["comparison"]
    assert record["result"]["csv_records"][1]["lines"] == [[2]]
    assert list(archive.replay(target, atol=0, rtol=0))[0]["ok"]
header = "row,column,raw_DN\n"
for data, reason in [("", "missing_reading"), ("0,0,\n", "missing_reading"), ("0,0,255", "saturated")]:
    obs["csv_text"] = header+data
    out = solve(**case)
    assert out["acceptance"]["status"] == "unresolved"
    assert reason in out["comparison"]["frames"][0]["pixels"][0][0]["flags"]
maps, info = parse(header+"0,2,0\n0,0,\n", [1,3])
assert maps["raw_DN"] == [[None,None,0]] and info["lines"] == [[3,None,2]]
for bad in ("0,0,1\n0,0,2", "1,0,3", "0,0,NaN", "0,0"):
    try:
        parse(header+bad, [1,1])
    except ValueError:
        pass
    else:
        raise AssertionError(bad)
