"""Synthetic asynchronous exposure exchange, #7 comment 8227194951."""
import json
import numpy as np
from scipy.linalg import solve_banded
from os_physics import solve as physics
from os_photonics.heat_tone import kernels
from os_photonics.equal_heat import extremes
from os_photonics.shell_pair import pair_waves
from os_photonics.vector_shell import solve
from os_photonics.shell_heat import point_heat
from equal_heat import predict, beam
from shell_heat import L, K, BATH

C = 2e6


def response(z, f):
    return kernels(depth_m=z, thickness_m=L, area_m2=L*L, conductivity_W_mK=K,
                   capacity_J_m3K=C, frequency_Hz=f)


def cells(z, power, f, n):
    h = L/n
    u = z/h-.5
    i = np.floor(u).astype(int)
    assert i.min() >= 0 and i.max()+1 < n
    load = np.zeros(n)
    np.add.at(load, i, power*(1-(u-i)))
    np.add.at(load, i+1, power*(u-i))
    np.testing.assert_allclose(load.sum(), power.sum(), rtol=1e-12, atol=0)
    np.testing.assert_allclose(load@((np.arange(n)+.5)*h), power@z, rtol=1e-12, atol=0)
    a = K*L**2/h
    matrix = np.full((3, n), -a, complex)
    matrix[1] = 2*a+2j*np.pi*f*C*h*L**2
    matrix[1, 0] += a
    matrix[1, -1] -= a
    t = solve_banded((1, 1), matrix, load)
    return np.array([t.mean(), t[-1]])


def windows(f, dc, signal, channel, blind):
    x, w = np.polynomial.legendre.leggauss(18)
    rows = []
    for i, start in enumerate((.01, .19, .38, .62, .88)):
        start += .04*channel
        duration = 1 if blind else .07+.023*i
        shift = (-1)**i*8e-5
        phase = 2*np.pi*(start+shift+duration*(1+x)/2)
        y = BATH+dc+w@(signal*np.exp(1j*phase)).real/2+(-1)**(i+channel)*8e-6
        rows.append([start/f, (start+duration)/f, y, 1e-5, 1e-4/f])
    return rows


def trial(j):
    particle, local = predict(j, 10, 14, 22, 45)
    for label, frame in (("z", np.eye(3)), ("x", np.eye(3)[[2, 0, 1]])):
        def kernel(p):
            return response((p@frame)[:, 2]*1e-9+L/2, 0)[0].real

        pair = extremes(local_heat=local, kernel=kernel)
        sources = []
        for v in pair["states"].T:
            out = solve(**particle, **pair_waves(beam, v), samples=True)
            src = point_heat(out, source="synthetic equal heat", axes_bench=frame)
            np.testing.assert_allclose(src["total_W"], beam["power_W"]*pair["heat_fraction"],
                                       rtol=1e-7, atol=0)
            sources.append((src["points_m"][:, 2]+L/2, src["power_W"]))
        for omega in (1, 10, 100):
            frequency = omega*K/(2*np.pi*C*L**2)
            exact, disks, checks = [], [], []
            for z, power in sources:
                dc = (response(z, 0)@power).real
                phasor = response(z, frequency)@power*.5
                exact.append(phasor)
                runs = [dict(frequency_Hz=frequency, **{
                    name: windows(frequency, dc[i], phasor[i], i, blind)
                    for i, name in enumerate(("span", "bead"))}) for blind in (False, True)]
                fit, blind = physics(dict(kind="fin_tones", runs=runs))["runs"]
                assert blind["status"] == "unresolved_projection"
                assert fit["status"] == "outer_bound"
                a, b, radius = fit["ac_ratio"]
                center = complex(a, b)
                disks.append((center, radius))
                checks.append(dict(dc_K=dc.tolist(), ratio=fit["ac_ratio"], blind=blind["status"],
                                   covered=bool(abs(phasor[0]/phasor[1]-center) <= radius)))
            gap = abs(disks[0][0]-disks[1][0])-sum(r for _, r in disks)
            rows = {}
            for n in (128, 512):
                approx = [cells(z, power*.5, frequency, n) for z, power in sources]
                def stack(t):
                    return np.vstack([*t, t[1]-t[0]])
                truth = stack(exact)
                residual = abs(stack(approx)-truth)
                valid = abs(truth) > 1e-10
                relative = np.divide(residual, abs(truth), out=np.zeros_like(residual), where=valid)
                rows[n] = dict(absolute_K=residual.tolist(), relative=relative.tolist(),
                               valid=valid.tolist(), passed=(valid & (relative <= .01)).tolist())
            yield dict(j=j, axis=label, omega_scaled=omega, frequency_Hz=frequency, disks=checks,
                       separation=gap, rows=rows, phasor_K=np.stack([np.real(exact), np.imag(exact)], -1).tolist())


if __name__ == "__main__":
    for j in (1, 3):
        for row in trial(j):
            print(json.dumps(row, allow_nan=False), flush=True)
