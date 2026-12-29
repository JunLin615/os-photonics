"""Challenge the assumed normal relay using a bounded secondary cone."""
import json
import sys
from os_photonics import solve
from receiver_noise import request
from read_envelope import instrument, exposure
from blocking_pairs import interpolate


def audit(table, angle, *, design=532, pairs=160, radius=0., pieces=1):
    settings = request()
    options = settings["exposure"]
    options["pump_delivery"] = 1.
    result = instrument(table, settings)
    assert not result["signal"]["uncovered_W"] and not result["pump"]["uncovered_W"]
    bands = [table["pump_nm"]]+[[l, l+1] for l in range(550, 900)]
    case = solve(dict(task="examples"))["pairband"]
    trials = solve([dict(case, polarization=p, design_nm=design, pairs=pairs,
                         layer_radius_nm=radius, bands_nm=bands,
                         range_deg=[angle*j/pieces, angle*(j+1)/pieces])
                    for j in range(pieces) for p in ("s", "p")])
    bounds = [r["result"]["bands"] for r in trials]
    pump = max(rows[0]["T"][1] for rows in bounds)
    spectrum = table["receiver"]["power_W_nm"]["rows"]
    qe = table["receiver"]["quantum_efficiency"]["rows"]
    assert all(float(w).is_integer() for w, _ in spectrum+qe)
    assert table["signal_nm"] == [550, 900]

    def weight(x):
        return x*interpolate(spectrum, x)*interpolate(qe, x)

    loss = total = 0.
    for i, (l, h) in enumerate(bands[1:], 1):
        mass = (weight(l)+4*weight((l+h)/2)+weight(h))/6
        total += mass
        loss += mass*(1-min(rows[i]["T"][0] for rows in bounds))
    fraction = result["signal"]["fraction"][0]-loss/total
    signal = [fraction*table["unfiltered_e_s_per_W"]*result["signal"]["incident_W"],
              result["signal"]["detected_e_s"][1]]
    assert fraction > 0
    e = exposure(signal, result["exposure"]["pump_e_s"], dict(options, pump_delivery=pump))
    print(json.dumps(dict(relay_deg=angle, design_nm=design, pairs=pairs, radius_nm=radius,
                          leakage_factor=pump,
                          signal_lower=fraction, window_s=e["common_time_s"])))
    return e["common_time_s"], fraction


def witness(table):
    # Set the pump polarization to p at both elements. One admissible
    # plate at the upper scale, all additive offsets zero.
    plate = dict(table["stack"], task="backside", angle_deg=46, polarization="p",
                 coherence=1, wavelength_nm=532)
    for k in ("layers", "back_layers"):
        plate[k] = [dict(l, thickness_nm=1.01*l["thickness_nm"]) for l in plate[k]]
    blocker = dict(task="film", incident_n=1.45, substrate_n=1.45, wavelength_nm=532,
                   angle_deg=10, polarization="p", layers=[
                       dict(n=n, thickness_nm=.999*532/(4*n)) for n in (1.508, 1.45)]*160)
    first, second = [r["result"]["T"] for r in solve([plate, blocker])]
    count = .001*.30*532e-9/(6.62607015e-34*299792458)*first*second*1e-7
    print(json.dumps(dict(relay_witness_deg=10, primary_T=first, secondary_T=second,
                          pump_only_e=count)))
    assert count > 20000


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf8") as stream:
        model = json.load(stream)
    window, fraction = audit(model, 5)
    assert window and fraction > .70
    assert audit(model, 6)[0] is None
    assert audit(model, 5, radius=.003)[1] > .70
    window, fraction = audit(model, 5, radius=.005)
    assert window and fraction < .70
    window, fraction = audit(model, 10, design=536, pairs=210, radius=.001, pieces=5)
    assert window and fraction > .70
    witness(model)
