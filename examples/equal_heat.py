"""Synthetic equal-heat pair. #7 comment 8225890421. Requires Physics."""
import numpy as np
from os_physics import solve as physics
from os_photonics.equal_heat import extremes
from os_photonics.shell_pair import response, pair_waves
from os_photonics.vector_shell import solve
from os_photonics.shell_heat import point_heat, deposit
from shell_heat import L, K, BATH, R, N, mean

beam = dict(wavelength_nm=532, na=.8, power_W=.001, basis="radial", charge=1,
            focus_nm=[25, -12, 40], radial=12, azimuth=33)


def predict(j, order, radial, polar, azimuth):
    def index(p):
        return N+.003*(2*np.linalg.norm(p, axis=-1)-1)*((p[..., 0]+1j*p[..., 1])**j).real

    particle = dict(radius_nm=R, core=N, shell_index=index, order=order, radial=radial,
                    polar=polar, azimuth=azimuth)
    row = response(beam=beam, particle=particle, polar=18, azimuth=43, local_heat=True)
    return particle, row["local_heat"]


def temperatures(row, n):
    step = L/n
    grid = deposit(points_m=row["points_m"], power_W=row["power_W"], shape=[n]*3,
                   spacing_m=[step]*3, origin_m=[-L/2]*3)
    grid.update(k_W_mK=K, faces={"z-": dict(temperature_K=BATH)})
    out = physics(dict(kind="thermal", grid=grid))
    power = np.array(out["power_W"])
    np.testing.assert_allclose(power.sum(), row["total_W"], rtol=1e-12)
    shifted = mean(np.array(out["grid"]["centers_m"]), power)
    return [mean(row["points_m"], row["power_W"]), shifted,
            np.mean(np.array(out["temperature_K"])-BATH)]


def study(j):
    _, low = predict(j, 8, 10, 16, 33)
    particle, high = predict(j, 10, 14, 22, 45)
    for axis, frame in [("z", np.eye(3)), ("x", np.eye(3)[[2, 0, 1]])]:
        def kernel(p):
            z = (p@frame)[:, 2]*1e-9+L/2
            return (L*z-z*z/2)/(K*L**3)

        a, b = [extremes(local_heat=q, kernel=kernel) for q in (low, high)]
        shift = np.linalg.norm(a["observable"]-b["observable"], 2)/np.linalg.norm(b["observable"], 2)
        if not shift <= 1e-4:
            raise ArithmeticError("unresolved readout matrix")
        sources = []
        for v in b["states"].T:
            out = solve(**particle, **pair_waves(beam, v), samples=True)
            sources.append(point_heat(out, source="synthetic equal heat", axes_bench=frame))
        powers = np.array([s["total_W"] for s in sources])
        np.testing.assert_allclose(powers, beam["power_W"]*b["heat_fraction"], rtol=1e-7)
        assert abs(powers[0]/powers[1]-1) <= 1e-7
        expected = b["interval"]*beam["power_W"]
        print(j, axis, "heat W", powers, "rise K", expected, "relative span",
              np.ptp(expected)/expected.mean(), "matrix shift", shift, flush=True)
        for n in (4, 8, 12):
            data = np.array([temperatures(s, n) for s in sources])
            np.testing.assert_allclose(data[:, 0], expected, rtol=1e-7)
            for name, (direct, mapped, grid) in zip(("low", "high", "difference"),
                                                     [*data, data[1]-data[0]]):
                if abs(direct) < 1e-4*expected.mean():
                    print(n, name, "too small for relative comparison")
                    continue
                error = np.array([mapped-direct, grid-mapped, grid-direct])/direct
                print(n, name, error, abs(error) <= .01, flush=True)


if __name__ == "__main__":
    for j in (1, 3):
        study(j)
