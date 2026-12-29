'use strict';
const waves = require('../os_photonics/waves.cjs');
const tau = 2 * Math.PI;
const base = {wavelength_nm: 600, dx_nm: 200, dy_nm: 200, z_nm: 150};
const plane = (h, w, kx, ky, amp = 1, shift = 0) =>
  Array.from({length: h}, (_, y) => Array.from({length: w}, (_, x) => {
    const phase = tau * (kx * x / w + ky * y / h) + shift;
    return [amp * Math.cos(phase), amp * Math.sin(phase)];
  }));

function near(a, b) {
  if (Array.isArray(b)) {
    if (a.length !== b.length) throw Error('shape mismatch');
    b.forEach((v, i) => near(a[i], v));
  } else if (!(Math.abs(a - b) < 1e-11)) {
    throw Error('expected ' + b + ', got ' + a);
  }
}

function rejects(args, reason) {
  try {
    waves({...base, ...args});
  } catch (e) {
    if (e.message.includes(reason)) return;
    throw e;
  }
  throw Error('invalid input accepted');
}

const normal = waves({...base, field: plane(3, 4, 0, 0), n: 2});
near(normal.field, plane(3, 4, 0, 0, -1));
near(normal.diagnostics.normalized_forward_flux, 1);

// Non-square, negative y frequency, oblique TM. ky/k = -3/5, kz/k = 4/5.
const oblique = waves({...base, ex: plane(5, 3, 0, 0, 0), ey: plane(5, 3, 0, -1)});
near(oblique.ey, plane(5, 3, 0, -1, 1, 0.2 * tau));
near(oblique.ez, plane(5, 3, 0, -1, 0.75, 0.2 * tau));
near(oblique.diagnostics.normalized_forward_flux, 1.25);

// Negative Nyquist kx/k = -1.5. Evanescent Ez is in quadrature.
const decay = Math.exp(-Math.PI * Math.sqrt(5) / 4);
const ev = waves({...base, ex: plane(1, 4, -2, 0), ey: plane(1, 4, 0, 0, 0)});
near(ev.ex, plane(1, 4, -2, 0, decay));
near(ev.ez, plane(1, 4, -2, 0, decay * 3 / Math.sqrt(5), -tau / 4));
near(ev.diagnostics.normalized_forward_flux, 0);
near(ev.diagnostics.nyquist_fraction, 1);
near(ev.diagnostics.evanescent_fraction, 1);
near(ev.diagnostics.output_transverse_mean_square, decay ** 2);

// A discrete slit has equal spectrum amplitudes. Its three bins have
// kz/k = 0,1,0 so only the DC term acquires a quarter-cycle phase.
const slit = [[[1, 0], [0, 0], [0, 0]]];
near(waves({...base, field: slit}).field,
     [[[2/3, 1/3], [-1/3, 1/3], [-1/3, 1/3]]]);
near(waves({...base, field: slit, z_nm: 0}).field, slit);
rejects({ex: plane(1, 3, 1, 0), ey: plane(1, 3, 0, 0, 0)}, 'grazing');
rejects({field: slit, z_nm: -1}, 'nonnegative');
rejects({field: [[[NaN, 0]]]}, 'finite');
rejects({field: slit, ex: slit}, 'ambiguous');
rejects({ex: slit, ey: [[[0, 0]]]}, 'width');
