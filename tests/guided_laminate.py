"""Transfer matrix control for heat generation and finite interface jumps."""
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_cap import cap_response, layered_response


def check():
    layers = [dict(thickness_m=d, conductivity_W_mK=k, capacity_J_m3K=c, contact_m2K_W=r)
              for d, k, c, r in [(.08, .5, 1.3, .08), (.11, 3.2, 2.1, .1), (.03, .4, 1., 0.)]]
    powers = [.2, 0., .8]
    for omega in (0., 1., 100.):
        for lateral in (0., 1.5, 100.):
            a = np.sqrt(lateral+1j*omega)
            z = np.tanh(a)/a if a else 1.
            args = dict(support_argument=a, support_resistance=1., lateral_per_m2=lateral,
                        omega=omega, source_fractions=powers)
            result = layered_response(**args, layers=layers)
            # State [T, inward q, 1, integral of T] in each layer.
            state = np.eye(4, dtype=complex)
            stored = []
            for m, power in zip(layers, powers):
                h, k, c, r = (m[key] for key in ("thickness_m", "conductivity_W_mK",
                                                "capacity_J_m3K", "contact_m2K_W"))
                loss = k*lateral+1j*omega*c
                state[3] = 0
                state = expm([[0., -h/k, 0., 0.], [-h*loss, 0., power, 0.],
                              [0., 0., 0., 0.], [h, 0., 0., 0.]]) @ state
                stored.append((state[3]/h, h*loss))
                state[0] -= r*state[1]
            rear = state[0]-z*state[1]
            initial = np.array([-rear[2]/rear[0], 0., 1., 0.])
            means = list(result["slices_m2K_W"])
            np.testing.assert_allclose([result["top_m2K_W"], result["flux_ratio"], *means],
                                       [initial[0], state[1] @ initial, *(u @ initial for u, _ in stored)],
                                       rtol=1e-10)
            loss = sum(t*v for t, (_, v) in zip(means, stored))
            assert abs(result["flux_ratio"]+loss-1) < 1e-12
            uniform = cap_response(**args, slices=3, **layers[0])
            equal = layered_response(**args, layers=[dict(layers[0], thickness_m=.08/3,
                                               contact_m2K_W=.08 if j == 2 else 0.) for j in range(3)])
            for name in ("mean_m2K_W", "top_m2K_W", "flux_ratio"):
                np.testing.assert_allclose(uniform[name], equal[name], rtol=1e-12)


if __name__ == "__main__":
    check()
