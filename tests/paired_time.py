from os_photonics.paired_time import infer
from os_photonics.timed_gain import infer as independent

args = dict(frequency_Hz=1, real=[.99, 1.01], imag=[-.01, .01], eta=[-1, 1], budget=128)


def channel(sign):
    return dict(phasor_K=[0, 1], slope=0,
                frames=[[0, 0, 3+sign*.02, .001, .01], [1, 1, 3-sign*.02, .001, .01]])


pair = [channel(1), channel(-1)]
assert independent(**args, channels=pair)["status"] == "witnessed"
assert infer(**args, channels=pair)["status"] == "incompatible"
fit = infer(**args, channels=pair[:1]*2)
assert fit["status"] == "witnessed"
assert fit["channels"][0]["shifts_s"] == fit["channels"][1]["shifts_s"]
assert infer(**args, channels=pair[:1], calibrations=[[0, 2, .1]])["status"] == "incompatible"
