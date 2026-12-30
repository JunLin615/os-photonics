"""Known photon scales and independent gain/dark checks."""
from fractions import Fraction
from os_photonics.split_exposure import fit

n = 10**8
base = dict(counts=[n//2+100, n//2+30], dark_counts=[1000, 300], dark_duration_ratio=10,
            efficiency_error=0., split_error=0., red_gain=[1., 1.], stable_dark=True,
            stationary=True, linear_poisson=True, unsaturated=True, power_response=True)
args = dict(channels=[base], red_fractions=["1/2"], alpha=.005)
result = fit(**args, nominal_range=[n, n])
assert result["status"] == "compatible"
for arm in result["channels"][0]["arms"]:
    assert Fraction(arm["light_mean"])-Fraction(arm["dark_mean"])/10 == n//2
assert fit(**args, nominal_range=[2*n, 2*n])["status"] == "incompatible"
double = dict(base, counts=[n+100, n+30])
assert fit(channels=[base, double], red_fractions=[.5, .5], alpha=.005)["status"] == "incompatible"
for frac in (0, 1):
    case = dict(base, counts=[frac*n+100, (1-frac)*n+30])
    result = fit(channels=[case], red_fractions=[frac], alpha=.005)
    assert result["status"] == "compatible"
    assert fit(channels=[case], red_fractions=[1-frac], alpha=.005)["status"] == "incompatible"
for bad in (dict(red_fractions=[2]), dict(nominal_range=[1, 0]), dict(channels=[])):
    try:
        fit(**dict(args, **bad))
    except ValueError:
        continue
    raise AssertionError(bad)

# Recover the signal means with independent gain and efficiency biases,
# including a nonzero split offset. Verify the raw arm equations.
cal = dict(base, counts=[61000000, 40000000], red_gain=[.995, 1.005],
           efficiency_error=.02, split_error=.015)
case = fit(channels=[cal], red_fractions=["59/100"], alpha=.005, nominal_range=[n]*2)
channel, = case["channels"]
red = Fraction(channel["red_fraction"])
assert red-Fraction("59/100") == Fraction(channel["split_shift"])
assert abs(Fraction(channel["split_shift"])) <= Fraction(cal["split_error"])
for part, arm in zip((red, 1-red), channel["arms"]):
    net = n*part*Fraction(arm["gain"])*Fraction(arm["efficiency"])
    assert net+Fraction(arm["dark_mean"])/10 == Fraction(arm["light_mean"])

from os_photonics.split_exposure import shared

# Equal calibration can fit either spectrum separately but not both together.
loose = dict(base, split_error=.01)
for fraction in (.495, .505):
    result = fit(channels=[loose], red_fractions=[fraction], alpha=.005, nominal_range=[n, n])
    assert result["status"] == "compatible"
pair = dict(channels=[loose], red_pairs=[[.495, .505]], alpha=.005, nominal_counts=n)
assert shared(**pair)["status"] == "incompatible"
common = shared(**dict(pair, red_pairs=[[.50001, .49999]]))
assert common["status"] == "compatible"
first, second = map(Fraction, common["channels"][0]["arms"][0]["light_means"])
assert first-second == n*(Fraction(.50001)-Fraction(.49999))
for f in (0, 1):
    end = dict(base, counts=[f*n+100, (1-f)*n+30])
    assert shared(**dict(pair, channels=[end], red_pairs=[[f, f]]))["status"] == "compatible"
