"""Exact high-dimensional pupil fits, issue #7 comment 8227121651."""
import json
import sys
from time import process_time
from os_photonics.pupil_standard import _solve
from pupil_band import cases, references


if __name__=="__main__":
    for j,_,meter,_,_ in cases():
        powers = set()
        start = process_time()
        result = _solve(meter=meter,calibration=references(),collect=powers)
        print(j,len(powers),process_time()-start,file=sys.stderr,flush=True)
        assert result["status"]=="not_excluded" and powers and result["witness"]
        print(json.dumps([result,sorted(powers)],default=str,sort_keys=True),flush=True)
