"""Synthetic fixed electronic delay shared across three optical beat pairs."""
from math import cos, sin, pi
from os_photonics import solve
from os_photonics.beat_timing import infer


def experiment(run=solve):
    base = run(dict(task="examples"))["wavebeat"]
    t0,phase = 33e-15,.4
    pairs = []
    for i,period_fs in enumerate((200,100,125)):
        # Second color is lower frequency. Simulate the delayed gate
        # explicitly, without using a phase offset to approximate time.
        waves = [600,1/(1/600-1/(299792458e9*period_fs*1e-15))]
        def request(step,delay,extra):
            second = step+extra
            return dict(base,window_s=[delay,delay+30e-15],lines=[
                base["lines"][0],dict(base["lines"][1],wavelength_nm=waves[1],
                ex=[[[2*cos(second),2*sin(second)]]])])
        steps = [0,2*pi/3,-2*pi/3]
        reference = run([request(s,0,0) for s in steps])
        raw = run([request(s,t0,phase) for s in steps])
        gates = []
        for j,(a,b) in enumerate(zip(reference,raw)):
            y = (.92+.07*i)*b["result"]["upper_forward_J"]+(i-1)*1e-31
            gates.append(dict(id=str(j),coefficients_J=a["result"]["phase_scan"]["coefficients_J"],
                              reading_J=[y-1e-32,y+1e-32],saturated=False))
        pairs.append(dict(id=str(period_fs),wavelengths_nm=waves,clock=base["clock"],
                          gain=[.8,1.2],offset_J=[-1e-30,1e-30],gates=gates))
    return dict(source="synthetic fixed clock",clock=base["clock"],
                offset_s=[-300e-15,300e-15],fit=pairs[:2],holdout=pairs[2:])


if __name__=="__main__":
    import json
    request = experiment()
    print(json.dumps(dict(request=request,result=infer(**request))))
