"""Check symmetric detuning cancellation against recursive Fresnel amplitudes."""
from itertools import product
from os_photonics import solve
from os_photonics.pupil_matrix import enclose, paired
from pupil_analyzer import design

stack = design["stack"]
for pol in ("s","p"):
    for span in (.1,.5,1):
        test = dict(stack=stack, polarization=pol, angle_deg=[47.5,47.6],
                    scale_range=[.99995,1.00005])
        low, high = paired(**test, center_nm=[531.95,532.05], excursion_nm=span)
        full = enclose(**test, wavelength_nm=[531.95-span,532.05+span])
        inputs = [dict(task="film", polarization=pol, angle_deg=theta, wavelength_nm=c+sign*z,
                       substrate_n=stack["substrate_n"],
                       layers=[dict(row, thickness_nm=row["thickness_nm"]*s) for row in stack["layers"]])
                  for theta,c,s,z,sign in product((47.5,47.53,47.6), (531.95,532.05),
                                                  (.99995,1.00005), (0,.45*span,span), (-1,1))]
        powers = [r["result"]["T"] for r in solve(inputs)]
        means = [(a+b)/2 for a,b in zip(powers[::2], powers[1::2])]
        print(pol,span,"paired",low,high,"sampled",min(means),max(means),"full",full)
        assert low <= min(means) <= max(means) <= high
        assert full[0] <= min(powers) <= max(powers) <= full[1]
        if pol=="p" and span==1:
            assert min(powers)<low and high<max(powers)
