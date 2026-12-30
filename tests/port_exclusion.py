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
