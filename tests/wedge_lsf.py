"""Absolute spectral calibration through a finite dispersive wedge."""
from os_photonics import wedge, wedge_system
from os_photonics.utilities import guide

# Symmetric triangular response at 530 nm, half throughput at 534 nm.
response = dict(source="synthetic", offsets_nm=[-2,0,2], rows=[
    dict(wavelength_nm=530,response_per_nm=[0,.5,0]),
    dict(wavelength_nm=534,response_per_nm=[0,.25,0])])
waves = [530,532,534]
def weights(band):
    return wedge_system.bin_weights(**response,wavelengths_nm=waves,bin_nm=band)

assert weights([531,533]) == [.125,.75*.75,.125*.5]
assert weights([500,600]) == [1,.75,.5]
assert weights([550,600]) == [0,0,0]
assert [sum(triple) for triple in zip(weights([500,531]),weights([531,533]),
                                     weights([533,600]))] == [1,.75,.5]

job = guide("wedge_system")["example"]
plate = job["plate"]
plate["beams"] = [dict(plate["beams"][i%2],wavelength_nm=w) for i,w in enumerate(waves)]
plate["substrate_n"] = dict(source="synthetic",samples=[[530,1.501,0],[534,1.5,0]])
channel = dict(id="bin", port="T",response=response,bin_nm=[531,533],min_W=.0002)
job["channels"] = [channel]
output = wedge_system.solve(**job)
result = output["channels"]["bin"]
assert output["status"] == "pass"
assert result["weights"] == [.125,.5625,.0625]
direct = wedge.solve(**plate,coherence=[0,.5,1])
for case in direct["cases"]:
    a,b,c = [r["slit_T_W"] for r in case["by_beam"]]
    ref = a/8+9*b/16+c/16
    power = sum(v*case["coherence"]**j for j,v in enumerate(result["coefficients_W"]))
    assert abs(power-ref)<1e-16
    print(case["coherence"],power)
# Missing coverage must stay unknown, even far from the bin.
plate["beams"][0]["wavelength_nm"] = 529
plate["substrate_n"] = 1.5
missing = wedge_system.solve(**job)
assert missing["status"] == "unknown"
assert missing["channels"]["bin"]["missing_beams"] == [0]
for bad in (dict(rows=[dict(wavelength_nm=531,response_per_nm=[0,.51,0])]),
            dict(offsets_nm=[-2,2,0]),dict(source="")):
    try:
        wedge_system.bin_weights(**dict(response,**bad),wavelengths_nm=waves,bin_nm=[531,533])
    except ValueError:
        continue
    raise AssertionError(bad)
