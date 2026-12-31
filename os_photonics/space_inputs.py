"""Synthetic spectral camera requests, also available without NumPy."""
import math


def example():
    def drive():
        return [[[[[5e-7,0.],[0.,5e-7]] if (i,j)==(1,2) else [[0.,0.],[0.,0.]]
                 for j in range(5)] for i in range(3)] for _ in range(2)]
    lines = [dict(wavelength_nm=w, drive_sqrt_J=drive(), responsivity_A_W=g)
             for w, g in [(532., .4), (640., .6)]]
    faces = [dict(z_nm=z, slope_xy=[.001, .0002], center_xy_nm=[dx, 0.], radius_nm=3000.,
                  thickness_nm=[90., 115.], table=[
                      dict(wavelength_nm=532., nk=[[1.9, .03], [1.42, .01]]),
                      dict(wavelength_nm=640., nk=[[1.8, .02], [1.38, .01]])])
             for z, dx in [(3000., 300.), (6500., -250.)]]
    u = 1/math.sqrt(2)
    pixel = dict(pitch_xy_nm=[1500., 1000.], width_xy_nm=[1300., 900.], center_xy_nm=[0., 0.],
                 analyzer_xy=[[[[u,0.],[0.,u]],[[u,0.],[0.,-u]]]])
    return dict(lines=lines, faces=faces, sensor_z_nm=9600., pixel=pixel,
                pitch_nm=900., dt_s=2e-15, steps=320, crop_limit_J=0., flight_limit_J=1e-22)


def registered_example():
    """Two rolling exposures and two heat windows on offset rectangular grids."""
    job = example()
    job["pixel"]["windows_s"] = [[[[0., 40e-15], [20e-15, 60e-15]]],
                                 [[[40e-15, 640e-15], [60e-15, 640e-15]]]]
    job["heat_windows_s"] = [[0., 50e-15], [50e-15, 640e-15]]
    face = job["faces"][0]
    face["state"] = dict(x_edges_nm=[-2250., 200., 2250.], y_edges_nm=[-1350., 1350.],
                         sag_nm=[[0., 5.]], temperature_K=[[[300., 320.]], [[305., 315.]]])
    face["heat_grid"] = dict(x_edges_nm=[-2250., -300., 900., 2250.],
                             y_edges_nm=[-1350., 0., 1350.])
    for row in face["table"]:
        base = row.pop("nk")
        row["thermal"] = dict(temperature_K=[290., 330.],
                              nk=[base, [[n+.002, k+.001] for n, k in base]])
    return job


def event_example():
    """Synthetic pulsed exposure with feedback and a prescribed second screen."""
    job = registered_example()
    face = job["faces"][0]
    for row in face["table"]:
        row["delay_sp_s"] = [1e-15, 1.2e-15]
    face["network"] = dict(capacity_J_K=[[[1e-14, 1e-14]]]*2,
                           links=[[0, 1, .005], [0, 2, .01], [1, 3, .01]],
                           bath_K=300., bath_W_K=[[[.002, .002]]]*2,
                           sag_nm_K=[[[.1, .1]]]*2)
    sag = dict(x_edges_nm=[-2250., 2250.], y_edges_nm=[-1350., 1350.], sag_nm=[[6.]])
    job["events"] = [dict(stop_tick=8), dict(stop_tick=24, states=[None, sag]),
                     dict(stop_tick=320)]
    return job


def local_example():
    """Two asynchronous axial impulses into one registered, heated moving face."""
    job = event_example()
    job["faces"] = job["faces"][:1]
    for line in job["lines"]:
        line["launch_ticks"] = [.125, 1.375]
    job.update(local=True, moving=True, fields=True,
               events=[dict(stop_tick=t, velocity_m_s=[.01]) for t in (5.48, 8., 320)])
    return job


def envelope_example():
    """Synthetic overlapping optical pulses on a tilted, weakly absorbing film."""
    field = [[[[math.exp(-(x/3)**2),0.],[0.,0.]] for x in range(-8,9)]]
    pulses = [dict(time_s=[t, t+1e-12, t+2e-12], xy_sqrt_W=field,
                   envelope=[[0, 0], peak, [0, 0]])
              for t, peak in [(0., [1., 0.]), (5e-13, [-.5, .3])]]
    face = dict(z_nm=80000., slope_xy=[.02, 0.], center_xy_nm=[0., 0.],
                radius_nm=15000., thickness_nm=[100.],
                table=[dict(wavelength_nm=600., nk=[[1.5, .02]], delay_sp_s=[1e-15]*2)])
    return dict(pulses=pulses, face=face, sensor_z_nm=150000., pitch_nm=2000.,
                velocity_m_s=3., gates_s=[[0., 1.4e-12], [1.4e-12, 4e-12]])
