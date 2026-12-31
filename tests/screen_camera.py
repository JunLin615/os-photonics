from os_photonics.screen_power import solve, compare
from os_photonics.utilities import guide

case = guide("screen_power")["example"]
cal = dict(source="synthetic maps", kind="synthetic", instrument="cam",
           exposure_s=.01, wavelength_nm=500, dark_id="dark", flat_id="flat",
           dark_DN=[[10]], dark_sigma_DN=[[1]], flat_DN=[[110]], flat_sigma_DN=[[2]],
           flat_W_m2=5e10, flat_sigma_W_m2=0, read_sigma_DN=[[1]],
           electrons_per_DN=[[2]], saturation_DN=[[255]])
obs = dict(id="blind", source="generated frame", kind="synthetic",
           split="holdout", raw_DN=[[72.5]])
camera = dict(step=1, calibration=cal, observations=[obs])
result = solve(**case, cameras=[camera])
missing = result["cameras"][0]
assert result["status"] == "partial" and missing["missing_modes"] == ["red"]
assert missing["comparison"]["frames"][0]["chi2"] is None
curve = dict(instrument="cam", source="synthetic", kind="synthetic",
             relative_DN_per_W=[[600,.5]])
check = compare(result, **camera, response=curve)
assert abs(check["equivalent_pixel_W"][0][0]-.00125) < 1e-15
assert check["comparison"]["frames"][0]["chi2"] < 1e-24
assert check["comparison"]["split_ids"]["holdout"] == ["blind"]
for bad in (dict(curve, instrument="other"), dict(curve, relative_DN_per_W=[[500,1]])):
    try:
        compare(result, **camera, response=bad)
    except ValueError:
        continue
    raise AssertionError("invalid calibration accepted")
