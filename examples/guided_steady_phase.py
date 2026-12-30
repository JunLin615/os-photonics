"""Phase-aware constant-drive bounds at three prescribed powers."""
from itertools import product
import json
from os_photonics.guided_steady_phase import compare

if __name__ == "__main__":
    for bits, n, power, pieces in product((96, 160), (64, 256), (600, 500, 650), (1, 4, 16)):
        case = dict(bits=bits, segments=n, peak_mW=power, pieces=pieces)
        print(json.dumps(dict(input=case, result=compare(**case))))
