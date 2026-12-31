"""Replay a saved synthetic table without OS Optics LC."""
from os_photonics import lc_exchange

one, zero, imaginary = [1, 0], [0, 0], [0, 1]
swap = [[zero, one], [one, zero]]
delay = [[imaginary, zero], [zero, imaginary]]
record = dict(schema="os-photonics/lc-reflection/1", source="synthetic",
              sampling=dict(incident_index=1.7), wavelength_nm=500, levels=[7, 0],
              reflection_xy=[swap, delay])
args = dict(pattern=[[0, 7]], dx_nm=1000, dy_nm=1000, incident_xy=[1, 2j])
request = lc_exchange.outgoing(record, **args)
assert request["ex"] == [[imaginary, [0, 2]]] and request["ey"] == [[[-2, 0], one]]
assert request["n"] == 1.7 and request["wavelength_nm"] == 500
for update in [dict(pattern=[[1]]), dict(pattern=[[False, 7]]), dict(z_nm=-1),
               dict(incident_xy=[[[1, 2]]]), dict(dx_nm=0)]:
    try:
        lc_exchange.outgoing(record, **dict(args, **update))
    except ValueError:
        continue
    raise AssertionError(update)

# Oblique records retain a non-bin-centred plane-wave carrier.
from math import sqrt
from os_photonics import solve
tilted = dict(record,schema="os-photonics/lc-reflection/2",polar_deg=30,azimuth_deg=90)
job = lc_exchange.outgoing(tilted,pattern=[[7]],incident_xy=[1,0],dx_nm=5000,dy_nm=6000)
result = solve(job)["result"]
assert abs(complex(*result["ez"][0][0])+1/sqrt(3))<1e-12
assert abs(result["diagnostics"]["normalized_forward_flux"]-2/sqrt(3))<1e-12

# A carrier across one active aperture has the same subcell samples
# as a tiled field with explicit centre phases.
from os_photonics.finite_aperture import _sources
from os_photonics._radiation import hemisphere
from cmath import exp
from math import tau, isclose
plane = dict(wavelength_nm=500,dx_nm=1200,dy_nm=1200,active_nm=[1000,1000],
             ex=[[one]],ey=[[zero]],field_unit_v_m=2,carrier_uv=[.25,-.15])
samples = list(_sources(plane,8,[0,0]))
for x,y,a,b in samples:
    z = exp(1j*tau*(x*.25-y*.15)/500)
    assert abs(a/31250-z)<1e-14 and b==0
def pair(z):
    return [z.real,z.imag]
grid = [[pair(a/31250) for x,y,a,b in samples[i:i+8]] for i in range(0,64,8)]
fine = dict(plane,dx_nm=125,dy_nm=125,active_nm=[125,125],ex=grid,ey=[[zero]*8]*8)
assert isclose(hemisphere(plane,16,32),hemisphere(fine,16,32),rel_tol=1e-13)
