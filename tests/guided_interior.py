"""Interior phasor controls and volume thermal virtual work."""
import numpy as np
from os_photonics.guided_interior import interior_fields, interior_budget


def check():
    points = np.array([[0., 0., 0.], [.2, .5, .1], [.25, .6, .8], [.7, 1., 1.]])
    m = np.zeros((3, 2, 2))
    m[2, 1] = [.75, .25]
    phase = np.cos(2*np.pi*points[:, 0])*np.cos(np.pi*points[:, 1])
    for f in (0., .8):
        t, v = interior_fields(size_m=[1.]*3, nodes_m=points, moments=m, frequency_Hz=f,
                               conductivity_W_mK=2., capacity_J_m3K=3., E_Pa=4., nu=0.,
                               density_kg_m3=1., mass_per_s=.3)
        w = 2*np.pi*f
        a = np.sqrt(5*np.pi**2+1j*w*1.5)
        b = np.sqrt(2.5*np.pi**2+(-w*w+.3j*w)/4)
        def shape(q):
            return phase*np.sinh(q*(1-points[:, 2]))/(q*np.cosh(q))
        np.testing.assert_allclose(t, 1.5*shape(a), atol=1e-13)
        np.testing.assert_allclose(v, .5*shape(b), atol=1e-13)
    t, v = interior_fields(size_m=[1.]*3, nodes_m=points, moments=[[[1., 1.]]], frequency_Hz=0.,
                           conductivity_W_mK=2., capacity_J_m3K=3., E_Pa=4., nu=0.,
                           density_kg_m3=1., mass_per_s=.3)
    np.testing.assert_allclose([t, v], np.array([.5*(1-points[:, 2])]*2))


def work():
    nodes = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [.2, .4, 1.]])
    temp = np.ones(4)
    probe = nodes[:, 2]
    fields = dict(temperature_K=[temp, 2*temp], axial_adjoint_m_N=[probe, -probe])
    out = interior_budget(nodes_m=nodes, tetrahedra=[[1, 0, 2, 3]], force_z_N=[0., 0., 0., 3.],
                          E_Pa=6., nu=0., alpha_per_K=1., temperature_K=temp, adjoint_m_N=probe,
                          fields=fields, reference_m=[0., 0.], mapped_m=[1., 3.])
    np.testing.assert_allclose(out["total"][:2], [(1+2j)*(1-1j), 3-3j])
    np.testing.assert_allclose(out["mixed"], [2., 0., 2.])


if __name__ == "__main__":
    check()
    work()
