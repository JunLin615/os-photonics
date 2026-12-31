"""Steady loaded current terminals with local carrier and load heat."""
import json
import math

from . import tetra_device, tetra_mesh, tetra_ports

_HC_OVER_Q_NM = 6.62607015e-34 * 299792458 * 1.e9 / 1.602176634e-19


def _cell(index, n):
    if type(index) is not int or not 0 <= index < n:
        raise ValueError("load requires a zero-based mesh cell")
    return index


def _photocarriers(lines, carrier_J_C, n):
    import numpy as np
    prompt = np.zeros(n)
    generated = np.zeros(n)
    absorbed = 0.
    for line in lines:
        w = line["wavelength_nm"]
        p = np.asarray(line["absorbed_W"])
        eta = np.asarray(line["quantum_yield"])
        if (not tetra_device._positive(w)
                or any(a.shape != (n,) or a.dtype.kind not in "fiu"
                       or not np.isfinite(a).all() or (a < 0).any() for a in (p,eta)) or (eta > 1).any()):
            raise ValueError("require nonnegative cell W, positive wavelength and yields in [0,1]")
        photon_V = _HC_OVER_Q_NM / w
        if not eta.any():
            prompt += p
            absorbed += math.fsum(p)
            continue
        if carrier_J_C > photon_V:
            raise ValueError("carrier energy exceeds photon energy")
        generated += p * eta / photon_V
        prompt += p * (1 - eta * (carrier_J_C / photon_V))
        absorbed += math.fsum(p)

    return prompt,generated,absorbed


def convert(*, lines, collection_s, recombination_s, carrier_J_C, bias_V,
            resistance_ohm, load_cell):
    """Steady state with a resistive load."""
    return _convert(**locals())


def _convert(*, lines, collection_s, recombination_s, carrier_J_C, bias_V,
             resistance_ohm, load_cell, memory=None, transport_step=None):
    """Map line absorption to local steady heat for one series-biased detector."""
    import numpy as np

    split = isinstance(resistance_ohm,dict)
    if split and (transport_step is None or not resistance_ohm or not isinstance(load_cell,dict)):
        raise ValueError("branch loads require transient transport and per-contact load cells")
    loads = list(resistance_ohm.values()) if split else [resistance_ohm]
    lifetimes = (collection_s, recombination_s) if transport_step is None else ()
    if (not lines or not all(map(tetra_device._positive,
                                  [*lifetimes, carrier_J_C, *loads]))
            or type(bias_V) not in (float, int) or not math.isfinite(bias_V) or bias_V < 0):
        raise ValueError("require lines, positive carrier and circuit data, nonnegative bias")
    n = len(lines[0]["absorbed_W"])
    for cell in (load_cell.values() if split else [load_cell]):
        _cell(cell,n)
    prompt,generated,absorbed = _photocarriers(lines,carrier_J_C,n)
    ledger = {}
    if memory is not None:
        dt, previous, old_V, capacitance = memory
    if transport_step is not None:
        ledger = transport_step(previous_C=previous, generated_A=generated)
        charge = np.asarray(ledger.pop("carrier_C"))
        collected = np.asarray(ledger.pop("collected_A"))
        recombination = carrier_J_C * np.asarray(ledger["recombined_A"])
    else:
        rate = 1/collection_s + 1/recombination_s
        charge = generated / rate if memory is None else (previous + dt*generated)/(1 + dt*rate)
        collected = charge / collection_s
        recombination = carrier_J_C * (charge / recombination_s)
    current = math.fsum(collected)
    extra = {}
    if split:
        names = ledger["contacts_A"].keys()
        if any(not isinstance(x,dict) or x.keys()!=names for x in
               (old_V,capacitance,resistance_ohm,load_cell)):
            raise ValueError("R, C and load cells must match the contact names")
        voltage = {}
        conversion = np.zeros(n)
        branches = {}
        for name,amps in ledger["contacts_A"].items():
            r,c,v0 = resistance_ohm[name],capacitance[name],old_V[name]
            v = (c*v0+dt*amps)/(c+dt/r)
            if v>carrier_J_C+bias_V:
                raise ValueError("branch voltage exceeds available energy per charge")
            voltage[name] = v
            conversion += (carrier_J_C+bias_V-v)*np.asarray(ledger["contact_cells_A"][name])
            branches[name] = dict(current_A=amps,voltage_V=v,load_W=v*v/r,
                                  capacitor_change_J=.5*c*(v-v0)*(v+v0),
                                  implicit_loss_J=.5*c*(v-v0)**2)
        ledger["branches"] = branches
        load = math.fsum(b["load_W"] for b in branches.values())
        extra = {k:math.fsum(b[k] for b in branches.values()) for k in
                 ("capacitor_change_J","implicit_loss_J")}
        heat = prompt+recombination+conversion
        for name,b in branches.items():
            heat[load_cell[name]] += b["load_W"]
    else:
        voltage = resistance_ohm * current
        if memory is not None:
            voltage = (capacitance*old_V + dt*current)/(capacitance + dt/resistance_ohm)
            extra = dict(capacitor_change_J=.5*capacitance*(voltage-old_V)*(voltage+old_V),
                         implicit_loss_J=.5*capacitance*(voltage-old_V)**2)
        if voltage > carrier_J_C + bias_V:
            raise ValueError("load voltage exceeds available carrier plus bias energy per charge")
        conversion = (carrier_J_C + bias_V - voltage) * collected
        heat = prompt + recombination + conversion
        load = current * voltage if memory is None else voltage**2/resistance_ohm
        heat[load_cell] += load
    if memory is not None:
        extra["carrier_change_J"] = carrier_J_C*math.fsum(charge-previous)
    bias = current * bias_V
    if not np.isfinite(heat).all() or not np.isfinite(charge).all():
        raise ArithmeticError("nonfinite detector state")
    return dict(heat_W=heat.tolist(), prompt_W=prompt.tolist(),
                recombination_W=recombination.tolist(), conversion_W=conversion.tolist(),
                generated_A=generated.tolist(), carrier_C=charge.tolist(),
                collected_A=collected.tolist(), current_A=current, voltage_V=voltage,
                bias_W=bias, load_W=load, load_cell=load_cell,
                residual_W=absorbed+bias-math.fsum(heat)
                - (math.fsum(extra.values())/dt if extra else 0.), **extra, **ledger)


def solve(*, mesh, materials, lines, optical, thermal, initial_K, tolerance_K,
          max_iterations, relaxation=1., background_W=None, detector=None):
    """Steady state with fixed source waves."""
    return _solve(**locals())


def _solve(*, mesh, materials, lines, optical, thermal, initial_K, tolerance_K,
           max_iterations, relaxation=1., background_W=None, detector=None,
           transient=None, memory=None, transport_step=None):
    """Hold each independent source wave fixed through local thermal feedback."""
    mesh = tetra_mesh.validate(mesh)
    count = len(mesh["regions"])
    drives = {}
    for line in lines:
        w = line["wavelength_nm"]
        if not tetra_device._positive(w) or w in drives:
            raise ValueError("supply one coherent source vector per distinct wavelength")
        if ("quantum_yield" in line) != (detector is not None):
            raise ValueError("supply detector and per-line quantum yields together")
        if "external_cell" in line:
            _cell(line["external_cell"], count)
        drives[w] = line
    if not drives:
        raise ValueError("supply at least one line")

    def response(w, line, eps):
        args = {k:v for k,v in line.items() if k not in ("quantum_yield", "external_cell")}
        ports = tetra_ports.solve(mesh=mesh, epsilon_r=eps, boundaries=optical, **args)
        return dict(wavelength_nm=w, epsilon_r=eps, wave=ports.pop("wave"), ports=ports)

    def deposit(responses):
        losses = [0.] * count
        outside = 0.
        for r in responses:
            line = drives[r["wavelength_nm"]]
            # A unitary return may leave signed roundoff. Keep it in the ledger.
            ports = r["ports"]
            for cell, watts in zip(ports["load_cells"], ports["load_W"]):
                losses[cell] += watts
            power = ports["untapped_W"]
            if "external_cell" in line:
                losses[line["external_cell"]] += max(0., power)
            else:
                outside += power
        details = dict(external_heat_W=losses, external_unmapped_W=outside)
        powers = [r["wave"]["absorbed_W"] for r in responses]
        if detector is not None:
            inputs = [dict(wavelength_nm=w, absorbed_W=r["wave"]["electric_W"],
                           quantum_yield=drives[w]["quantum_yield"])
                      for w,r in zip(drives,responses)]
            conversion = _convert(lines=inputs, memory=memory, transport_step=transport_step, **detector)
            details["detector"] = conversion
            powers = [conversion["heat_W"]] + [r["wave"]["magnetic_W"] for r in responses]
        return [*powers, losses], details

    out = tetra_device._iterate(mesh, materials, drives, response, deposit, thermal,
                                initial_K, tolerance_K, max_iterations, relaxation, background_W, transient)
    incoming = math.fsum(x for r in out["lines"] for x in r["ports"]["source_net_W"])
    escape = math.fsum(r["wave"]["escaped_W"] for r in out["lines"])
    bath = out["thermal"]["fixed_out_W"] + math.fsum(out["thermal"]["convection_out_W"].values())
    out["system_residual_W"] = (incoming + out.get("detector", {}).get("bias_W", 0.)
                                + (0. if background_W is None else math.fsum(background_W))
                                - escape - out["external_unmapped_W"] - bath)
    if transient:
        dt = transient["dt_s"]
        d = out["detector"]
        stored = math.fsum([out["thermal"]["storage_J"], d["carrier_change_J"],
                            d["capacitor_change_J"], d["implicit_loss_J"]])
        out["system_residual_J"] = out["system_residual_W"]*dt - stored
        out["system_residual_W"] = out["system_residual_J"]/dt
    return out


def example():
    """Synthetic two-colour reverse-biased detector with a coupled passive return."""
    grid, device = tetra_device.example()["steps"]
    mesh = tetra_mesh.box(**grid["arguments"])
    profiles = {name: [[1e14,0,0] if n == name else [0,0,0] for n in mesh["regions"]]
                for name in ("base","film")}
    reflection = dict(base=dict(base=[0,.1],film=[.5,0]), film=dict(base=[.3,0],film=[0,-.1]))
    lines = [dict(wavelength_nm=w, profiles_m2_inv=profiles, reference_ohm=50,
                  incident_sqrt_W=dict(base=[0,0],film=[.0004,0]), reflection=reflection,
                  quantum_yield=[eff if n=="film" else 0 for n in mesh["regions"]],
                  external_loads=[dict(cell=7,coupling=dict(base=[0,.2],film=[.3,0]))],
                  external_cell=0) for w,eff in [(532,.7),(640,.5)]]
    args = device["arguments"]
    del args["drives"]
    return dict(args, mesh=mesh, lines=lines, detector=dict(
        collection_s=2e-9, recombination_s=3e-9, carrier_J_C=1.2, bias_V=.5,
        resistance_ohm=1e6, load_cell=1))


if __name__ == "__main__":
    import sys
    print(json.dumps(solve(**json.load(sys.stdin)), allow_nan=False))
