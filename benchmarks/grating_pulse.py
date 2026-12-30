"""Synthetic TE grating, coherent first-order receiver and a timed gate."""
from cmath import exp
from math import pi, sqrt, sin
from os_photonics import session

# Eight equal-energy coherent bins. External media vacuum, normal incidence.
DEVICE = dict(task="grating",period_nm=1000,thickness_nm=140,fill=.4,
              ridge_n=[1.5,.02],groove_n=1,incident_n=1,substrate_n=1,angle_deg=0)
OMEGA = [3+k*pi/40 for k in range(-4,4)]
BIN_J_M = 1e-15


def response(run, harmonics, slices, shift_nm):
    inputs = [dict(DEVICE,harmonics=harmonics,slices=slices,shift_nm=shift_nm,
                   wavelength_nm=2*pi*299.792458/w) for w in OMEGA]
    rows = [o["result"] for o in run(inputs)]
    fields = []
    selected = 0.
    for r in rows:
        pair = {}
        for o in r["orders"]:
            m = o["m"]
            if abs(m)!=1:
                continue
            q = o["q_back"][0]
            if not q>0:
                raise ValueError("first orders must propagate in every bin")
            pair[m] = sqrt(q)*complex(*o["t"])
            assert abs(abs(pair[m])**2-o["T"])<1e-12
            selected += o["T"]/len(rows)
        assert len(pair)==2 and abs(r["balance_error"])<1e-11
        fields.append(pair)
    return dict(fields=fields,selected=selected,absorption=sum(r["A"] for r in rows)/len(rows))


def receive(run, fields, x_nm):
    # Equal-weight, even output superposition referenced to the exit face.
    mode = [sum(v*exp(2j*pi*m*x_nm/DEVICE["period_nm"]) for m,v in pair.items())/sqrt(2)
            for pair in fields]
    # Identity stack for the periodic pulse synthesis and finite exposure.
    amplitudes = [[sqrt(BIN_J_M)*z.real,sqrt(BIN_J_M)*z.imag] for z in mode]
    r, = run([dict(task="pulse",stack=dict(polarization="s",substrate_n=1),
                   amplitudes=amplitudes,omega0_rad_fs=3,domega_rad_fs=pi/40,
                   gates_fs=[[-5,5]])])
    out = r["result"]["transmitted"]
    total = len(fields)*BIN_J_M
    return out["energy_J_m"]/total,out["gates"][0]["energy_J_m"]/total


def benchmark(run):
    centered = response(run,4,24,0)
    for h,n in [(2,12),(3,12),(3,24),(4,24)]:
        shifted = response(run,h,n,30)
        passed,gate = receive(run,shifted["fields"],250)
        null = max(abs(pair[1]*exp(2j*pi*.28)+pair[-1]*exp(-2j*pi*.28))
                   for pair in shifted["fields"])
        assert null<1e-11
        assert abs(passed-shifted["selected"]*sin(.06*pi)**2)<1e-12
        print("TE harmonics, slices, selected, absorption, matched, gated",
              h,n,shifted["selected"],shifted["absorption"],passed,gate)
    for first,last in zip(centered["fields"],shifted["fields"]):
        for m,z in first.items():
            assert abs(z*exp(-2j*pi*m*.03)-last[m])<1e-11
    bright,bright_gate = receive(run,centered["fields"],0)
    assert abs(bright-centered["selected"])<1e-12
    assert abs(gate-bright_gate*sin(.06*pi)**2)<1e-12
    assert .00244<gate<.00246


if __name__=="__main__":
    with session() as run:
        benchmark(run)
