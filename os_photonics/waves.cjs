'use strict';

// All grids are rows of y, with x varying fastest. The forward transform
// divides by the sample count so that each bin is a plane wave amplitude.
const tau = 2 * Math.PI;
const norm2 = ([a, b]) => a * a + b * b;
const product = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c];
const grid = (h, w, fn) => Array.from({length: h}, (_, y) =>
  Array.from({length: w}, (_, x) => fn(y, x)));

// Precompute one axis plan and reuse it for all lines. Never pad to a
// different length, which would change the physical Fourier frequencies.
function axisPlan(n, inverse) {
  const roots = Array.from({length: n}, (_, k) => {
    const angle = (inverse ? tau : -tau) * k / n;
    return [Math.cos(angle), Math.sin(angle)];
  });
  const divisor = inverse ? 1 : n;
  if (n & (n - 1)) {
    return at => Array.from({length: n}, (_, k) => {
      let real = 0, imag = 0;
      for (let j = 0; j < n; j++) {
        const [r, i] = product(at(j), roots[(k * j) % n]);
        real += r;
        imag += i;
      }
      return [real / divisor, imag / divisor];
    });
  }

  // Radix-2 decimation in time. Copy each input line in bit-reversed
  // order, then form butterflies in private scratch space.
  const order = new Uint32Array(n);
  for (let i = 1; i < n; i++) {
    order[i] = (order[i >> 1] >> 1) + (i & 1) * (n >> 1);
  }
  const re = new Float64Array(n), im = new Float64Array(n);
  return at => {
    for (let i = 0; i < n; i++) {
      const z = at(order[i]);
      re[i] = z[0];
      im[i] = z[1];
    }
    for (let span = 2; span <= n; span *= 2) {
      const half = span / 2, stride = n / span;
      for (let start = 0; start < n; start += span) {
        for (let k = 0; k < half; k++) {
          const a = start + k, b = a + half;
          const root = roots[k * stride];
          const real = re[b] * root[0] - im[b] * root[1];
          const imag = im[b] * root[0] + re[b] * root[1];
          re[b] = re[a] - real;
          im[b] = im[a] - imag;
          re[a] += real;
          im[a] += imag;
        }
      }
    }
    return Array.from({length: n}, (_, i) => [re[i] / divisor, im[i] / divisor]);
  };
}

function transform(field, inverse = false) {
  const h = field.length, w = field[0].length;
  const across = axisPlan(w, inverse);
  const down = h === w ? across : axisPlan(h, inverse);
  const rows = field.map(row => across(i => row[i]));
  const columns = Array.from({length: w}, (_, x) => down(j => rows[j][x]));
  return grid(h, w, (y, x) => columns[x][y]);
}

function checkGrid(field, h, w) {
  if (!Array.isArray(field) || field.length !== h) throw Error('invalid grid height');
  for (const row of field) {
    if (!Array.isArray(row) || row.length !== w) throw Error('invalid grid width');
    for (const p of row) {
      if (!Array.isArray(p) || p.length !== 2 ||
          !Number.isFinite(p[0]) || !Number.isFinite(p[1])) {
        throw Error('samples must be finite [real, imaginary] pairs');
      }
    }
  }
}

function direction(j, count, step, lambda) {
  const order = 2 * j < count ? j : j - count;
  // For even grids choose the negative order at Nyquist.
  return order / count * (lambda / step);
}

module.exports = function waves(input) {
  const {wavelength_nm, n = 1, dx_nm, dy_nm, z_nm, field, ex, ey} = input;
  if (![wavelength_nm, n, dx_nm, dy_nm].every(v => Number.isFinite(v) && v > 0)
      || !Number.isFinite(z_nm) || z_nm < 0) {
    throw Error('positive wavelength, index, pitches and nonnegative distance required');
  }
  const vector = field === undefined;
  if (!vector && (ex !== undefined || ey !== undefined)) throw Error('ambiguous field');
  const first = vector ? ex : field;
  const h = first?.length, w = first?.[0]?.length;
  if (!(h >= 1 && w >= 1 && h <= 128 && w <= 128)) throw Error('grid axes require 1..128 samples');
  checkGrid(first, h, w);
  if (vector) checkGrid(ey, h, w);

  const lambda = wavelength_nm / n;
  const distance = tau * z_nm / lambda;
  if (!(lambda > 0) || ![lambda, distance, lambda / dx_nm, lambda / dy_nm].every(Number.isFinite)) {
    throw Error('invalid optical scales');
  }
  const a = transform(first);
  const b = vector ? transform(ey) : null;
  const c = vector ? grid(h, w, () => [0, 0]) : null;
  let inputNorm = 0, outputNorm = 0, evanescent = 0, nyquist = 0, flux = 0;
  let grazingResidual = 0;
  for (let y = 0; y < h; y++) {
    const v = direction(y, h, dy_nm, lambda);
    for (let x = 0; x < w; x++) {
      const u = direction(x, w, dx_nm, lambda);
      const q = 1 - u * u - v * v;
      if (!Number.isFinite(q)) throw Error('frequency overflow');
      const grazing = Math.abs(q) < 1e-14;
      const s = grazing ? 0 : Math.sqrt(Math.abs(q));
      const phase = q < 0 ? [Math.exp(-distance * s), 0] :
        [Math.cos(distance * s), Math.sin(distance * s)];
      const amplitude = norm2(a[y][x]) + (vector ? norm2(b[y][x]) : 0);
      inputNorm += amplitude;
      outputNorm += amplitude * norm2(phase);
      if (q < 0 && !grazing) evanescent += amplitude;
      if (2 * x === w || 2 * y === h) nyquist += amplitude;
      let longitudinal = 0;
      if (vector) {
        // k.E = 0, with kz/k = s or i*s. At grazing incidence the
        // tangential field alone cannot fix Ez. Resolve with Ez = 0.
        const dot = a[y][x].map((e, i) => u * e + v * b[y][x][i]);
        if (grazing) {
          grazingResidual += norm2(dot);
        } else {
          const ez = product(dot, q < 0 ? [0, 1 / s] : [-1 / s, 0]);
          longitudinal = norm2(ez);
          c[y][x] = product(ez, phase);
        }
        b[y][x] = product(b[y][x], phase);
      }
      if (q > 0) flux += s * (amplitude + longitudinal);
      a[y][x] = product(a[y][x], phase);
    }
  }
  if (![inputNorm, outputNorm, flux].every(Number.isFinite)) throw Error('field overflow');
  if (grazingResidual > 1e-24 * inputNorm) throw Error('incompatible grazing vector bin');
  const diagnostics = {
    input_transverse_mean_square: inputNorm,
    output_transverse_mean_square: outputNorm,
    evanescent_fraction: inputNorm ? evanescent / inputNorm : null,
    nyquist_fraction: inputNorm ? nyquist / inputNorm : null,
    normalized_forward_flux: flux,
    undersampled_propagating_disk: dx_nm > lambda / 2 || dy_nm > lambda / 2
  };
  const result = vector ? {ex: transform(a, true), ey: transform(b, true), ez: transform(c, true)}
    : {field: transform(a, true)};
  for (const values of Object.values(result)) checkGrid(values, h, w);
  return {...result, diagnostics};
};
