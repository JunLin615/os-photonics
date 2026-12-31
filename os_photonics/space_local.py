"""Continuous-time axial impulse queues on registered moving film cells."""
import heapq
from types import SimpleNamespace

import numpy as np

from .space_guide import _pairs
from .space_paths import C
from .space_relay import _power


def _window(w, t):
    return (w[..., 0] <= t) & (t < w[..., 1])


class LocalClock:
    """One wavelength. Independent columns, coherent coincident two-port impulses."""

    def __init__(self, run, steps, dt, count, fields):
        self.dt = dt
        self.speed = dt*C*1e6
        self.fields = fields
        self.gaps, self.film, self.last = [], {}, {}
        self.forward, self.reverse = [
            [SimpleNamespace(info=dict(direction=d, medium="vacuum", intercepts=[]))
             for _ in range(count+1)] for d in (1, -1)]
        run.history = [0.]*steps
        run.result.update(clock="axial_impulses", launch_ticks=run.launch.tolist())
        if fields:
            run.result.update(arrivals=[], deposits=[])

    def advance(self, run, screens, start, stop, position, shifts, sensor_z,
                gates, read, heat_windows, flags):
        shape = run.rho.shape[:2]
        z = np.stack([np.zeros(shape), *[x+s.sag for x, s in zip(position, screens)],
                      np.full(shape, sensor_z)])
        for h in (0., stop-start):
            if np.any(np.diff(z+h*shifts[:, None, None], axis=0) <= 0):
                raise ValueError("intersecting local moving surfaces")
        delays = [np.array(s.info["delay_sp_s"])/(2*self.dt) for s in screens]
        out = SimpleNamespace(incoming=0., escape=0., clipped=0., collision=0.,
                              arrived=0., frames=0.)
        # Entry in xy, scattering and exit in local sp. Priority ensures
        # all zero half-delays at a given time are applied in causal order.
        queue, pending = [], {}

        def schedule(key, channel, value):
            if not value.any():
                return
            store = pending if key[0] < stop else self.film
            if key not in store:
                store[key] = {}
                if store is pending:
                    heapq.heappush(queue, key)
            if channel in store[key]:
                flags.add("unresolved_order_collision")
                out.collision += _power(value)
            else:
                store[key][channel] = value

        def flight(t, origin, target, side, cell, value):
            if not value.any():
                return
            d = 1-2*side
            i = target+1
            speed = self.speed-d*shifts[i]
            distance = d*(z[i][cell]+(t-start)*shifts[i]-origin)
            hit = t+distance/speed
            if hit >= stop:
                self.gaps.append((t, origin, target, side, cell, value))
                return
            if hit < start:
                # A prescribed displacement has swept through a packet.
                flags.add("unresolved_state_crossing")
                hit = start
            if hit <= t:
                raise ValueError("gap below time resolution")
            link = self.reverse[i] if side else self.forward[i-1]
            link.info["intercepts"].append(dict(cell_yx=list(cell), launch_tick=t,
                tick=hit, flight_ticks=hit-t, origin_nm=origin,
                target_nm=z[i][cell]+(hit-start)*shifts[i]))
            phase = np.exp(2j*np.pi*self.speed*(hit-t)/run.wave)
            schedule((hit, 0, target, cell), side, phase*value)

        old_film, self.film = self.film, {}
        for key, entries in old_film.items():
            for channel, x in entries.items():
                schedule(key, channel, x)
        old_gaps, self.gaps = self.gaps, []
        for packet in old_gaps:
            t, origin, target, side, cell, _ = packet
            source = target+2*side
            d = 1-2*side
            if d*(z[source][cell]-origin) > self.speed*(start-t):
                flags.add("unresolved_state_crossing")
            flight(*packet)
        for j in np.flatnonzero((run.launch >= start) & (run.launch < stop)):
            out.incoming += _power(run.drive[j])
            for cell in np.ndindex(shape):
                flight(run.launch[j], 0., 0, 0, cell, run.drive[j][cell])

        while queue:
            key = heapq.heappop(queue)
            t, stage, i, cell = key
            # A few ulps of path-dependent rounding can split a
            # coherent arrival. Never silently merge distinct impulses.
            address = (stage, i, cell)
            previous = self.last.get(address)
            if previous is not None and t-previous <= 8*np.spacing(t):
                flags.add("unresolved_coincidence")
            self.last[address] = t
            entries = pending.pop(key)
            when = t*self.dt
            if i == len(screens):
                u = entries[0]
                energy = _power(u)
                out.arrived += energy
                run.history[int(t)] += energy
                rho = np.outer(u, u.conj())
                run.rho[cell] += rho
                if gates is not None and read is not None:
                    instant = np.zeros_like(run.rho)
                    instant[cell] = rho
                    out.frames += run.gain*_window(gates, when)*read(instant)
                if self.fields:
                    run.result["arrivals"].append(dict(tick=t, cell_yx=list(cell),
                                                        xy_sqrt_J=_pairs(u)))
                continue
            s = screens[i]
            factors = np.sqrt([1-s.beta, 1+s.beta])
            if stage == 0:
                for side, u in entries.items():
                    energy = _power(u)
                    if s.mask[cell]:
                        out.clipped += energy
                        continue
                    momentum = (1-2*side)*energy
                    s.impulse += momentum/(C*1e-3)
                    s.work += s.beta*momentum
                    x = factors[side]*(s.axes[cell]@u)
                    for p, a in enumerate(x):
                        schedule((t+delays[i][cell][p], 1, i, cell), (p, side), a)
                continue
            x = np.zeros((2, 2), complex)
            for channel, a in entries.items():
                x[channel] = a
            if stage == 1:
                heat = np.einsum("pi,plij,pj->l", x.conj(), s.Q[cell], x).real
                where = (slice(None), *cell)
                s.heat[where] += heat
                if heat_windows is not None:
                    s.gated[(slice(None), *where)] += _window(heat_windows, when)[:, None]*heat
                if self.fields:
                    run.result["deposits"].append(dict(tick=t, face=i, cell_yx=list(cell),
                                                        layer_J=heat.tolist()))
                y = np.einsum("pij,pj->pi", s.S[cell], x)
                for p, side in np.ndindex((2, 2)):
                    schedule((t+delays[i][cell][p], 2, i, cell), (p, side), y[p, side])
            else:
                left, right = (s.axes[cell].T@x/factors[::-1]).T
                momentum = _power(left)-_power(right)
                s.work += s.beta*momentum
                s.impulse += momentum/(C*1e-3)
                origin = z[i+1][cell]+(t-start)*shifts[i+1]
                if i:
                    flight(t, origin, i-1, 1, cell, left)
                else:
                    out.escape += _power(left)
                flight(t, origin, i+1, 0, cell, right)
        out.storage = dict(gap_queue_J=sum(_power(p[-1]) for p in self.gaps),
                           film_queue_J=sum(_power(x) for e in self.film.values() for x in e.values()),
                           gap_filter_J=0., film_filter_J=0.)
        return out
