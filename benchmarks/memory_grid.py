"""Close the continuous comparison with a finite horizon. #7 8238309514."""
import json
from memory_uniform import setup, study
from os_photonics.memory_uniform import interpolate


def compare():
    _,_,rates,amp,control,initial = setup()
    for row in study():
        for panels in (2048,8192):
            times = [row["ns"]*1e-9,row["ns"]*1.11e-9]
            bounds = [interpolate(rates_per_s=rates, amplitudes_K=amp[j],
                                  tail_K=control["tail_K"][0,j], initial_K=initial[j],
                                  gain=.8,tau_s=times,horizon_s=5e-6,panels=panels,
                                  padding_K=1e-18) for j in (0,1)]
            limits = [min(a["half_width_K"],b) for a,b in zip(bounds,row["half_width_K"])]
            assert all(low<=high for low,high in zip(row["max_sample_lower_K"],limits))
            yield dict(ns=row["ns"],panels=panels,grid=bounds,combined_K=limits,
                       nK=max(limits)<=1e-9,pK=max(limits)<=1e-12)


if __name__ == "__main__":
    for row in compare():
        print(json.dumps(row,allow_nan=False),flush=True)
