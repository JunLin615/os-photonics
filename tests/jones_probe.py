"""Equal-power polarization identity and exact hard-error propagation."""
import numpy as np
from os_photonics.jones_probe import states, recover

q = states(squared_norm=2)
np.testing.assert_allclose(np.sum(abs(q)**2, axis=1), 2)
a = np.arange(16).reshape(4, 4)*(1+2j)
matrix = a+a.conj().T
readings = [np.vdot(v, matrix@v).real for v in q]
result = recover(squared_norm=2, readings=readings, errors=[1e-12]*16)
assert np.linalg.norm(result["matrix"]-matrix, ord=2) <= result["operator_error"]
exact = recover(squared_norm=2, readings=[2]*16, errors=[0]*16)
np.testing.assert_array_equal(exact["matrix"], np.eye(4))
assert exact["operator_error"] == 0
for errors in ([0]*15, [-1]*16, [np.inf]*16):
    with np.testing.assert_raises(ValueError):
        recover(squared_norm=2, readings=readings, errors=errors)

for ratio in (0, .25, .5, .875):
    repeat = [ratio, 2*ratio+32, 0]
    out = recover(squared_norm=2, readings=[34]*16, errors=[0]*16, repeat=repeat)
    assert out["bias_interval"] == ["32", "32"]
    assert out["operator_error"] == 0
    np.testing.assert_array_equal(out["matrix"], np.eye(4))
for repeat in ([1, 3, 0], [-1, 3, 0], [.25, 3, -1]):
    with np.testing.assert_raises(ValueError):
        recover(squared_norm=2, readings=[34]*16, errors=[0]*16, repeat=repeat)

from os_photonics.jones_probe import timed

settings = dict(squared_norm=2, readings=[34+4*t for t in range(1, 17)],
                errors=[0]*16, times_s=list(range(1, 17)), power_ratio=.5)
anchors = [[0, 33, 0], [17, 101, 0]]
out = timed(**settings, anchors=anchors)
np.testing.assert_array_equal(out["matrix"], np.eye(4))
assert out["operator_error"] == 0 and out["initial"] == "32" and out["slope_per_s"] == "4"
for bad in (anchors[::-1], [[0, 33, 0], [2, 41, 0]]):
    with np.testing.assert_raises(ValueError):
        timed(**settings, anchors=bad)

from os_photonics.jones_probe import pilot

assert pilot(anchors=anchors, reading=[8, 65, 0])["status"] == "unresolved"
quadratic = [[0, 33, 0], [17, 390, 0]]
check = pilot(anchors=quadratic, reading=[8, 129, 0])
assert check["status"] == "incompatible" and check["curvature_lower"] == "2"
curved = dict(settings, readings=[34+4*t+t*t for t in range(1, 17)])
fit = timed(**curved, anchors=quadratic, curvature=2)
assert np.linalg.norm(fit["matrix"]-np.eye(4), ord=2) <= fit["operator_error"]

from fractions import Fraction
from os_photonics.jones_probe import _peano

assert _peano([0, 1, 4], [Fraction(-3, 4), 1, Fraction(-1, 4)]) == Fraction(3, 2)
assert _peano([0, 1, 2, 3], [1, -3, 3, -1]) == Fraction(3, 2)
assert timed(**settings, anchors=anchors, shared=True)["operator_error"] == 0
out = timed(**curved, anchors=quadratic, curvature=2, shared=True)
assert np.linalg.norm(out["matrix"]-np.eye(4), ord=2) <= out["operator_error"] < out["separate_error"]

from os_photonics.jones_probe import segmented

for points in (quadratic, [quadratic[0], [8, 129, 0], quadratic[1]]):
    local = segmented(**curved, anchors=points, curvature=2)
    assert np.linalg.norm(local["matrix"]-np.eye(4), ord=2) <= local["operator_error"]
    if len(points) == 2:
        assert local["operator_error"] == out["operator_error"]
        np.testing.assert_array_equal(local["matrix"], out["matrix"])

from os_photonics.jones_probe import shutter_errors

assert shutter_errors(times_s=[2, 0], widths_s=[2, 2], errors=[0, 1], curvature=2) == [
    Fraction(1, 3), Fraction(4, 3)]
with np.testing.assert_raises(ValueError):
    shutter_errors(times_s=[2, 0], widths_s=[3, 2], errors=[0, 1], curvature=2)

from os_photonics.jones_probe import _functional

v = np.array([1, .5j, -2j, .25])
weights = _functional(v)
assert abs(sum(weights[i]*readings[i]/2 for i in range(16))-np.vdot(v, matrix@v).real) < 1e-12
exact = segmented(**settings, anchors=anchors, curvature=0, inputs=[v, np.zeros(4)])
assert exact["predictions"] == [dict(value=5.3125, error=0), dict(value=0, error=0)]

for coherence in ((0, 0), (Fraction(3, 5), Fraction(4, 5)), (.5, -.25)):
    row = _functional(v, coherence)
    z = complex(*coherence)
    c = v[:2].conj()@matrix[:2, 2:]@v[2:]
    expected = np.vdot(v, matrix@v).real+2*((z-1)*c).real
    assert abs(sum(row[i]*readings[i]/2 for i in range(16))-expected) < 1e-12
with np.testing.assert_raises(ValueError):
    _functional(v, (1, .01))

# M02 = 3-4i. The disk gradient is (6, 8), of norm ten.
disk = dict(settings, readings=[0]*6+[6, 8]+[0]*8, anchors=[[0, 0, 0], [17, 0, 0]],
            curvature=0, inputs=[[1, 0, 1, 0]], power_ratio=0)
assert segmented(**disk, coherence=(.5, 0), coherence_radius=.5)["predictions"] == [
    dict(value=3, error=5)]
for radius in (-1, .51):
    with np.testing.assert_raises(ValueError):
        segmented(**disk, coherence=(.5, 0), coherence_radius=radius)

# Out of order, repeated times and a sign change between knots.
assert _peano([2, 0, 1, 3, 1], [3, 1, -1, -1, -2]) == Fraction(3, 2)

# (x-y)^2 is minimized inside an edge rather than at a vertex.
box = dict(disk, readings=[2, 0, 2, 0, 1, 1, 0, 2]+[0]*8)
result = segmented(**box, arm_amplitudes=((0, 2), (1, 1)))
assert result["predictions"] == [dict(value=.5, error=.5)]
result = segmented(**disk, coherence=(0, 0), coherence_radius=1,
                   arm_amplitudes=((0, 2), (1, 3)))
assert result["predictions"] == [dict(value=0, error=60)]
for bad in (((2, 1), (1, 3)), ((1, 1), (-1, 3))):
    with np.testing.assert_raises(ValueError):
        segmented(**disk, arm_amplitudes=bad)

from os_photonics.jones_probe import gain_intervals

gain_case = dict(settings, curvature=0, anchors=anchors,
                 gains=[[1, 1]]*16, anchor_gains=[[1, 1]]*2)
gain_result = gain_intervals(**gain_case)
assert gain_result["intervals"] == [["2", "2"]]*16 and gain_result["operator_error"] == 0
gain_case["anchor_gains"] = [[2, 3]]*2
assert gain_intervals(**gain_case)["status"] == "unresolved"
gain_case["anchor_gains"] = [[3, 3]]*2
assert gain_intervals(**gain_case)["intervals"] == [["-2", "-2"]]*16
with np.testing.assert_raises(ValueError):
    gain_intervals(**dict(gain_case, gains=[[0, 1]]*16))

gain_case["anchor_gains"] = [[1, 1]]*2
common = gain_intervals(**gain_case, gain_offset=(-.5, 1))
assert common["intervals"][0] == ["1", "4"]
assert common["denominator"] == ["1/4", "1"]
for bad in ((-1, 0), (1, 0)):
    with np.testing.assert_raises(ValueError):
        gain_intervals(**gain_case, gain_offset=bad)

from os_photonics.jones_probe import gain_predictions

query = dict(gain_case, inputs=[[1, 0, 0, 0], [0, 0, 0, 0]])
out = gain_predictions(**query, gain_offset=(-.5, 1))
assert out["predictions"] == [["1/2", "2"], ["0", "0"]]
with np.testing.assert_raises(ValueError):
    gain_predictions(**query, gain_offset=(-1, 1))

joint = dict(disk, gains=[[1, 1]]*16, anchor_gains=[[1, 1]]*2,
             coherence=(0, 0), coherence_radius=1, arm_amplitudes=((0, 2), (1, 3)))
assert gain_predictions(**joint, gain_offset=(-.5, 1))["predictions"] == [["-120", "120"]]

varied = dict(gain_case, anchors=[[0, 32, 0], [17, 101, 0]], power_ratio=[0, .5])
assert gain_intervals(**varied)["intervals"] == [["2", "2"]]*16
for bad in ([.5], [0, 1], [-.1, .5]):
    with np.testing.assert_raises(ValueError):
        gain_intervals(**dict(varied, power_ratio=bad))

# Only a nonlocal dark anchor can resolve the first denominator.
far = dict(gain_case, anchors=[[0, 34, 0], [8, 66, 0], [17, 100, 0]],
           anchor_gains=[[2, 2]]*3, power_ratio=[.5, .5, 0])
assert gain_intervals(**far)["status"] == "unresolved"
assert gain_intervals(**far, all_pairs=True)["intervals"] == [["2", "2"]]*16
far["anchors"][1][1] += 1
assert gain_intervals(**far, all_pairs=True)["status"] == "incompatible"

from os_photonics.jones_probe import gain_witness

case = dict(readings=[0]*16, anchor_readings=[0, 0], power_ratio=Fraction(7, 8),
            gain_radius=Fraction(1, 15), squared_norm=2, product=Fraction(14, 15),
            inputs=[[1, 0, 0, 0]])
for signal in (2, -2):
    witness = gain_witness(**case, first=signal)
    assert witness["signed_lower"] == "1" and witness["predictions"] == [str(signal//2)]
assert gain_witness(**dict(case, gain_radius=.06), first=2)["status"] == "unresolved"

from os_photonics.jones_probe import nonnegative_response

assert nonnegative_response(signals=[0]*16)
assert nonnegative_response(signals=[1]*5+[0]+[1]*10)  # imaginary off-diagonal at the PSD limit
assert not nonnegative_response(signals=[1]*5+[3]+[1]*10)
assert not nonnegative_response(signals=[0]*4+[1]+[0]*11)

# An absolute additive reading can break the scale ambiguity.
singular = dict(gain_case, anchors=[[0, 34, 0], [17, 102, 0]], anchor_gains=[[2, 2]]*2)
assert gain_intervals(**singular)["status"] == "unresolved"
assert gain_intervals(**singular, first_background=(36, 36))["intervals"] == [["2", "2"]]*16
assert gain_intervals(**gain_case, first_background=(40, 41))["status"] == "incompatible"

slope = dict(singular, first_background=(36, 36), first_slope=(4, 4))
assert gain_intervals(**slope)["intervals"] == [["2", "2"]]*16
assert gain_intervals(**dict(slope, first_slope=(5, 5)))["status"] == "incompatible"
assert gain_intervals(**dict(slope, power_ratio=0))["status"] == "incompatible"
with np.testing.assert_raises(ValueError):
    gain_intervals(**singular, first_slope=(4, 4))

from os_photonics.jones_probe import positive_lower

# y0=0 forces the whole first row to vanish for a PSD matrix.
pairs = [(1, 1)]*16
pairs[0] = (0, 0)
for i in range(4, 10):
    pairs[i] = (0, 1)
assert positive_lower(intervals=pairs, squared_norm=1, vector=[1, 1, 0, 0], tie="lower")["lower"] == "0"
lo = positive_lower(intervals=pairs, squared_norm=1, vector=[1, 1, 0, 0])
assert 0 < Fraction(lo["lower"]) <= 1 and lo["history"][0] == "0"
assert positive_lower(intervals=[(-1, -1)]*16, squared_norm=1,
                      vector=[1, 0, 0, 0])["status"] == "incompatible"

try:
    import scipy.optimize
except ImportError:
    pass
else:
    joint_lo = positive_lower(intervals=pairs, squared_norm=1, vector=[1, 1, 0, 0],
                              joint=True, steps=12)
    assert 0 <= Fraction(joint_lo["lower"]) <= 1
    # Avoid relying on how an LP solver resolves a degenerate optimum.
    pairs[5:10] = [(.5, .5)]*5
    unique = positive_lower(intervals=pairs, squared_norm=1, vector=[1, 1, 0, 0], joint=True)
    assert 0 < Fraction(unique["lower"]) <= 1
