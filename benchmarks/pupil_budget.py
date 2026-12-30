"""Fixed monitor exposure with deliberately correlated synthetic calibration."""
from math import cos, exp, log, pi, sin, sqrt
from os_photonics.pupil_budget import compare
from os_photonics.pupil_stokes import SharedMonitor

layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15, 1.45]*8]
a, b = [.73, .75], [-.01, .01]
design = dict(source="synthetic two lobes", target_nm=532, pilot_nm=600,
              stack=dict(layers=layers, substrate_n=1.52), limit=.04,
              target=[dict(u=a, v=b, incident_W=.5), dict(u=b, v=a, incident_W=.5)],
              tiles=[4, 4], angle_panels=16)
reading = dict(reading=[.947, .953], gain=[.995, 1.005], offset=[-.002, .002])
assessment = dict(readings=dict(negative=reading), calibration_source="synthetic",
                  weight_error=1/510, chromatic_error=.005)
common = dict(center_nm=5.32, scale=.01, pilot=[.003, .001], target=[.003, .001])
independent = dict(center_nm=.1, scale=.0001, shift=[.0001, .0001])
trial = dict(design=design, assessment=assessment, source="synthetic common scale",
             common=common, independent=independent, fwhm_nm=[.4, .5], spectral_panels=2)
r = compare(**trial)
for key in ("independent_box", "shared_position", "shared_optics", "shared_all"):
    print(key, r[key])
    assert r[key]["status"] == ("below" if key == "shared_all" else "unresolved")
assert r["effective_wavelength"] and r["independent_shift"] == [[-.0061, .0061], [-.0021, .0021]]
segment = r["segments"][0]
assert segment["shift"] == [[-.0001, .0001]]*2
optical = segment["transfer"]
transfer = SharedMonitor(**design).transfer(**{k: optical[k] for k in
    ("source", "center_nm", "fwhm_nm", "scale_range", "spectral_panels", "cutoff_sigma")})
for axis, margin in r["shared_all"]["extra_shift"].items():
    for factor in (.99, 1.01):
        def interval(name):
            radius = .0001+(margin*factor if axis in (name, "equal") else 0)
            return [-radius, radius]
        replay = transfer.assess(**assessment, shift_u=interval("u"), shift_v=interval("v"))
        assert replay["status"] == ("below" if factor < 1 else "unresolved")
        print(axis, factor, replay["residual_W"][1])


def matrix(wavelength, scale, h, pol):
    a, b, c, d = 1, 0, 0, 1
    for layer in layers:
        n = layer["n"]
        q = sqrt(n*n-h)
        y = q if pol == "s" else n*n/q
        phi = 2*pi*q*layer["thickness_nm"]*scale/wavelength
        x, z = cos(phi), sin(phi)
        a, b, c, d = a*x-b*z*y, a*z/y+b*x, c*x+d*z*y, d*x-c*z/y
    air, glass = sqrt(1-h), sqrt(1.52**2-h)
    if pol == "p":
        air, glass = 1/air, 1.52**2/glass
    return 4*air*glass/((air*a+glass*d)**2+(c+air*glass*b)**2)


def direct(center, scale, width, n):
    # Uniform .95 survival. Each x-polarized ray and its axis-swapped
    # partner together give the s+p sum. Use physical wavelength and
    # scaled thickness independently in each layer.
    total = norm = 0.
    for k in range(4*n):
        x = 6*((k+.5)/(4*n)-.5)
        wavelength = center+x*width
        weight = exp(-4*log(2)*x*x)
        norm += weight
        for i in range(n):
            for j in range(n):
                h = (.73+.02*(i+.5)/n)**2+(-.01+.02*(j+.5)/n)**2
                total += weight*sum(matrix(wavelength, scale, h, p) for p in ("s", "p"))/2
    return .95*(total/norm/n/n-.04)


for n in (5, 10):
    common_results = [direct(532*s, s, .45*s, n) for s in (.99, 1., 1.01)]
    assert max(common_results)-min(common_results) < 1e-14
    independent_result = direct(537.32, .99, .45, n)
    print("Physical replay", n, common_results, independent_result)
    assert r["shared_all"]["residual_W"][0] < min(common_results)
    assert max(common_results) < r["shared_all"]["residual_W"][1] < 0
    assert 0 < independent_result < r["independent_box"]["residual_W"][1]

# A dispersive coating must keep the physical wavelength interval.
tabulated = dict(source="synthetic", samples=[[510, 2.151, 0], [555, 2.149, 0]])
stack = dict(design["stack"], layers=[dict(layers[0], n=tabulated), *layers[1:]])
shifted = dict(common, target=[.002, .001])
control = compare(**dict(trial, design=dict(design, stack=stack), common=shifted,
                         panels=2, fwhm_nm=[0, 0]))
assert not control["effective_wavelength"]
assert control["segments"][0]["transfer"]["center_nm"] == (526.58, 532.1)
assert control["segments"][1]["shift"][0] == [-.0001, .0011]
print("Dispersive", control["shared_all"])
