'use strict';

// Relative permeability 1. Positive z propagation, exp(-i omega t).
const Z0 = 376.730313668;
const halfPi = Math.PI / 2;
const finite = Number.isFinite;

function grid(x) {
  if (!Array.isArray(x) || !x.every(finite)) {
    throw new TypeError('x_nm must be a finite coordinate array');
  }
}

function checkLaunch({x_nm: x, E_V_m, H_A_m}) {
  grid(x);
  if (x.length < 3 || x.length % 2 === 0 ||
      x.some((v, i) => i > 0 && v <= x[i - 1])) {
    throw new RangeError('launch needs an odd number of increasing samples >= 3');
  }
  for (const a of [E_V_m, H_A_m]) {
    if (!Array.isArray(a) || a.length !== x.length ||
        !a.every(v => Array.isArray(v) && v.length === 2 && v.every(finite))) {
      throw new TypeError('expected one [re, im] pair per launch coordinate');
    }
  }
}

function integrate(x, values, step) {
  let sum = 0;
  for (let i = step; i < x.length; i += step) {
    sum += (x[i] - x[i - step]) * 0.5e-9 * (values[i] + values[i - step]);
  }
  return sum;
}

function power([r, i]) {
  return r * r + i * i;
}

// The tangential modal E and H at the reference plane are real.
// Projection against a backward mode reverses the transverse magnetic field.
function project(launch, field, sign) {
  const {x_nm: x, E_V_m: e, H_A_m: h} = launch;
  const sampled = x.map(field);
  const amplitude = (direction, step) => [0, 1].map(k =>
    sign * 0.25 * integrate(x, sampled.map((p, i) =>
      e[i][k] * p.h + direction * h[i][k] * p.e), step));
  const forward = amplitude(1, 1);
  const backward = amplitude(-1, 1);
  return {
    forward, backward,
    forward_W_m: power(forward),
    backward_W_m: power(backward),
    forward_delta_W_m: Math.abs(power(forward) - power(amplitude(1, 2))),
    backward_delta_W_m: Math.abs(power(backward) - power(amplitude(-1, 2))),
    sampled_mode_W_m: sign * 0.5 * integrate(x, sampled.map(p => p.e * p.h), 1)
  };
}

module.exports = function modes(input) {
  const {n_core: nc, n_clad: ns, wavelength_nm, thickness_nm,
    polarization, x_nm = [], launch} = input;
  if (![nc, ns, wavelength_nm, thickness_nm].every(v => finite(v) && v > 0)
      || nc <= ns || !['TE', 'TM'].includes(polarization)) {
    throw new RangeError('need TE or TM, positive wavelength and thickness, n_core > n_clad > 0');
  }
  grid(x_nm);
  if (launch !== undefined) checkLaunch(launch);

  const te = polarization === 'TE';
  const sign = te ? -1 : 1;
  const a = thickness_nm * 0.5e-9;
  const k = 2e9 * Math.PI / wavelength_nm;
  const V = k * a * Math.sqrt((nc - ns) * (nc + ns));
  const ratio = te ? 1 : (nc / ns) ** 2;
  const count = Math.ceil(V / halfPi);
  if (!finite(V) || !(V > 0) || !finite(ratio) || count > 4096 ||
      count * (x_nm.length + (launch?.x_nm.length ?? 0)) > 1e6) {
    throw new RangeError('unsupported scale or excessive number of mode samples');
  }
  const result = {
    method: 'symmetric-slab-angle-bisection', polarization,
    wavelength_nm, thickness_nm, n_core: nc, n_clad: ns, V, x_nm,
    normalization_W_m: 1, modes: [], warnings: []
  };
  if (Math.abs(V - Math.round(V / halfPi) * halfPi) < 1e-12 * Math.max(1, V)) {
    result.warnings.push('Near cutoff. Mode count is sensitive to input rounding.');
  }

  for (let order = 0; order < count; order++) {
    // u = V cos(theta), w = V sin(theta). No tangent poles.
    const gap = V - order * halfPi;
    if (gap <= 0) break;
    const residual = t => gap - 2 * V * Math.sin(t / 2) ** 2
      - Math.atan2(ratio * Math.sin(t), Math.cos(t));
    let lo = 0, hi = halfPi;
    for (let j = 0; j < 90; j++) {
      const mid = (lo + hi) / 2;
      if (residual(mid) > 0) lo = mid;
      else hi = mid;
    }
    const theta = (lo + hi) / 2;
    const u = V * Math.cos(theta);
    const w = V * Math.sin(theta);
    const n_eff = Math.hypot(ns, w / (a * k));
    if (!(n_eff > ns && n_eff < nc)) {
      result.warnings.push('Excluded unresolved order ' + order + ' at index precision limit.');
      continue;
    }
    const even = order % 2 === 0;
    const edge = even ? Math.cos(u) : Math.sin(u);
    const core = a * (1 + (even ? 1 : -1) * Math.sin(2 * u) / (2 * u));
    const tails = a * edge ** 2 / w;
    const weight = n => te ? n_eff / Z0 : n_eff * Z0 / (n * n);
    const scale = Math.sqrt(2 / (core * weight(nc) + tails * weight(ns)));
    if (!finite(scale) || scale <= 0) throw new RangeError('invalid field normalization');

    function field(x) {
      const t = x / (thickness_nm / 2);
      const inside = Math.abs(t) <= 1;
      const n = inside ? nc : ns;
      let value, derivative;
      if (inside) {
        value = even ? Math.cos(u * t) : Math.sin(u * t);
        derivative = u / a * (even ? -Math.sin(u * t) : Math.cos(u * t));
      } else {
        value = (even ? 1 : Math.sign(t)) * edge * Math.exp(-w * (Math.abs(t) - 1));
        derivative = -Math.sign(t) * w / a * value;
      }
      return te
        ? {e: scale * value, h: -scale * value * weight(n),
           longitudinal: -scale * derivative / (k * Z0)}
        : {e: scale * value * weight(n), h: scale * value,
           longitudinal: scale * Z0 * derivative / (k * n * n)};
    }

    const samples = x_nm.map(field);
    result.modes.push({
      order, parity: even ? 'even' : 'odd', n_eff, beta_rad_m: k * n_eff,
      u, w, residual_rad: residual(theta),
      core_fraction: 0.5 * scale ** 2 * core * weight(nc),
      fields: {
        E_V_m: samples.map(p => [p.e, 0]),
        H_A_m: samples.map(p => [p.h, 0]),
        [te ? 'Hz_A_m' : 'Ez_V_m']: samples.map(p => [0, p.longitudinal])
      },
      ...(launch ? {overlap: project(launch, field, sign)} : {})
    });
  }
  if (launch) {
    const flux = launch.E_V_m.map(([r, i], j) =>
      sign * 0.5 * (r * launch.H_A_m[j][0] + i * launch.H_A_m[j][1]));
    result.launch_W_m = integrate(launch.x_nm, flux, 1);
    result.launch_delta_W_m = Math.abs(result.launch_W_m - integrate(launch.x_nm, flux, 2));
    result.unprojected_net_W_m = result.launch_W_m - result.modes.reduce(
      (s, {overlap: p}) => s + p.forward_W_m - p.backward_W_m, 0);
  }
  return result;
};
