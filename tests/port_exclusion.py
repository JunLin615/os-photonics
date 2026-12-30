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
