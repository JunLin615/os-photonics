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


def delayed(run):
    from os_photonics.order_gates import gates, complementary
    inputs = [dict(DEVICE,task="conical",harmonics=4,shift_nm=30,
                   wavelength_nm=2*pi*299.792458/w) for w in OMEGA]
    vector = [{o["m"]:o["s_axis"][1]*complex(*o["jones"][1][1])
               for o in item["result"]["orders"] if o["side"]=="T" and abs(o["m"])==1}
              for item in run(inputs)]
    total = len(OMEGA)*BIN_J_M
    windows = [[-40,40],[-5,5],[5,15]]
    def solve_pair(fields,delay=10):
        def order(m):
            return [sqrt(BIN_J_M)*pair[m] for pair in fields]
        return gates(order(1),order(-1),period_nm=1000,omega0_rad_fs=3,
                     domega_rad_fs=pi/40,delay_fs=delay,gates_fs=windows,
                     source="synthetic shifted TE grating",run=run)
    reference = solve_pair(vector)
    for row in solve_pair(vector,0)["gates"]:
        assert row["status"]=="cancellation_limited" and abs(row["minimum_x_nm"]-280)<1e-8
    errors = []
    for slices in (24,48):
        packet = solve_pair(response(run,4,slices,30)["fields"])
        errors.append(max(abs(r["minimum_x_nm"]-v["minimum_x_nm"])
                          for r,v in zip(packet["gates"],reference["gates"])))
    assert errors[1]<.05<errors[0]
    full,early,late = [r["minimum_x_nm"] for r in reference["gates"]]
    assert 289<full<290 and 370<early<371 and 398<late<399
    # Independently sum both combs at the full-period optimum in the
    # early gate. Compare a nonstationary point to test the sign of V.
    energy = 0.
    for j in range(1024):
        t = -5+10*(j+.5)/1024
        field = sum(v*exp(1j*(m*2*pi*full/1000+w*((10 if m==1 else 0)-t)))
                    for w,pair in zip(OMEGA,vector) for m,v in pair.items())
        energy += abs(field)**2*BIN_J_M/2*10/80/1024
    at_full = complementary(reference,1,full)
    assert abs(at_full["even_J_m"]-energy)<1e-8*total
    assert abs(at_full["even_J_m"]+at_full["odd_J_m"]-reference["gates"][1]["pair_J_m"])<1e-12*total
    assert at_full["even_J_m"]>reference["gates"][1]["minimum_J_m"]+.0005*total
    print("Delayed pair x nm",full,early,late,"axial errors nm",errors,
          "early fractions",at_full["even_J_m"]/total,reference["gates"][1]["minimum_J_m"]/total)


if __name__=="__main__":
    with session() as run:
        benchmark(run)
        delayed(run)
