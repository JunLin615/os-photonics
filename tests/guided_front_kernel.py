"""Analytic pulse series and finite-volume checks of monotone heat transport."""
import numpy as np
from scipy.linalg import expm
from os_photonics.guided_disturbance import _film_limit
from os_photonics.guided_cycle import example
from os_photonics.guided_thermal_trap import _surface


def check():
    material = dict(capacity_J_m3K=1., conductivity_W_mK=1.)
    board = dict(material, area_m2=1., height_m=.6,
                 cap=dict(material, thickness_m=.4, contact_m2K_W=0.))
    shifts = [.1, .5, 1., 2., 4., 8.]
    k = np.pi*(.5+np.arange(4096))
    for period in (.2, 1., 10.):
        for on in (.01, .05, .1):
            response = np.sum(2*np.sin(.4*k)/k**3*np.expm1(-k*k*on)/np.expm1(-k*k*period))
            bound, _ = _film_limit(board, on, period, shifts)
            joint, _ = _film_limit(board, on, period, shifts, double_shift=True)
            assert 0 < response <= joint+1e-10 and joint <= bound
    assert _film_limit(board, 0., None, shifts) == (0., None)

    stack = example()["thermal"]
    single, _ = _film_limit(stack, 1e-7, None, shifts)
    joint, rate = _film_limit(stack, 1e-7, None, shifts, double_shift=True)
    assert 0. < joint < single and rate == 1e7
    cap, area = stack["cap"], stack["area_m2"]
    for n in (8, 16):
        depths = np.repeat([cap["thickness_m"], stack["height_m"]], n)/n
        cond = np.repeat([cap["conductivity_W_mK"], stack["conductivity_W_mK"]], n)
        capacity = np.repeat([cap["capacity_J_m3K"], stack["capacity_J_m3K"]], n)*depths*area
        half = .5*depths/(area*cond)
        links = half+np.r_[half[1:], 0.]
        links[n-1] += cap["contact_m2K_W"]/area
        diff = np.eye(2*n)-np.eye(2*n, k=1)
        op = (diff.T @ np.diag(1/links) @ diff)/capacity[:, None]
        step = np.r_[np.ones(n), np.zeros(n)]
        front = [1.]
        for t in np.geomspace(1e-11, 1e-3, 40):
            state = expm(-op*t) @ step
            assert state.min() >= -1e-12 and np.diff(state).max() <= 1e-10
            front.append(state[0])
        assert max(np.diff(front)) <= 1e-10
        memory = np.linalg.solve(op, step)[0]
        reference = _surface(stack, np.array([capacity[:n].sum()]), 0.)[0]
        np.testing.assert_allclose(memory, reference, atol=0., rtol=1e-10)


if __name__ == "__main__":
    check()
