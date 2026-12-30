import numpy as np
from os_photonics.port_exclusion import exclude

x = np.array([[1., 1j]])
y = np.array([[.1, -.1j]])
r = [.01, .01]
args = dict(incident=x, outgoing=y, input_radius=r, output_radius=r, margin=1e-10)
mode = (.2*x, .2*x)
result = exclude(**args, modes=[mode])
assert result["status"] == "excluded"
w = result["witness"]
for t in np.linspace(-1., 1., 21):
    z = w["drive"]
    delta = np.linalg.norm((y+t*mode[1])@z)-np.linalg.norm((x+t*mode[0])@z)
    assert delta-.02*sum(abs(z)) >= w["gap"]-1e-14
assert exclude(**dict(args, output_radius=[.21, .21]), modes=[])["status"] == "unresolved"
assert exclude(**dict(args, outgoing=0*y), modes=[])["status"] == "unresolved"

# Two repeated measured inputs can be distinguished by a hidden drive.
assert exclude(**args, modes=[], hidden_input=[.1, .1])["status"] == "unresolved"
assert exclude(**args, modes=[], hidden_input=[.01, .01])["status"] == "excluded"
for bad in ([-1., 0.], [1.], [float("nan"), 1.]):
    try:
        exclude(**args, modes=[], hidden_input=bad)
    except ValueError:
        continue
    raise AssertionError
# Orthogonal amplitudes add in quadrature. An additive radius would miss this.
single = dict(incident=[[3]], outgoing=[[5.5]], modes=[], input_radius=[0],
              output_radius=[0], margin=1e-10)
assert exclude(**single, hidden_input=[4])["status"] == "excluded"
assert exclude(**dict(single, input_radius=[4]))["status"] == "unresolved"

linked = dict(args, modes=[], hidden_input=[1, 1])
assert exclude(**linked, hidden_links=[(0,1,1j,.01)])["status"] == "excluded"
assert exclude(**linked, hidden_links=[(0,1,-1j,.01)])["status"] == "unresolved"
assert exclude(**linked, hidden_links=[(0,1,1j,.3)])["status"] == "unresolved"
for bad in ([(1,0,1,0)], [(0,1,1,0)]*2, [(0,1,1,-1)], [(0,1,complex(1,float("nan")),0)]):
    try:
        exclude(**linked, hidden_links=bad)
    except ValueError:
        continue
    raise AssertionError
# A nonzero passive three-drive history with shared complex hidden components.
for angle in np.linspace(-.3, .3, 11):
    h = np.array([1, 1j, -1], complex)*np.exp(1j*angle)
    h[1] += .01
    h[2] += .01j
    z = np.array([[.1, .1j, -.1]])
    out = .6*z+.8*h
    result = exclude(incident=z, outgoing=out, modes=[], margin=1e-10,
                     input_radius=[0]*3, output_radius=[0]*3, hidden_input=[1.1]*3,
                     hidden_links=[(1,2,1j,0), (0,1,1j,.01)])
    assert result["status"] == "unresolved"
# Pure hidden throughput into one measured output. A false equality
# across a 0.2 rad shift wrongly excludes a passive unit map.
phase = dict(incident=[[0, 0]], outgoing=[[1, np.exp(.2j)]], modes=[], margin=1e-10,
             input_radius=[0,0], output_radius=[0,0], hidden_input=[1,1], local_pairs=True)
assert exclude(**phase, hidden_links=[(0,1,1,0)])["status"] == "excluded"
assert exclude(**phase, hidden_links=[(0,1,1,.2)])["status"] == "unresolved"
