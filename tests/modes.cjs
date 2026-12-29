'use strict';

const modes = require('../os_photonics/modes.cjs');
function near(x, y, tol = 1e-12) {
  if (!(Math.abs(x - y) <= tol)) throw new Error(x + ' differs from ' + y);
}

const slab = {n_core: Math.SQRT2, n_clad: 1, wavelength_nm: 1000};
for (const polarization of ['TE', 'TM']) {
  // Manufacture u = w, so tan(u) = 1 (TE) or 2 (TM).
  const root = polarization === 'TE' ? Math.PI / 4 : Math.atan(2);
  const thickness_nm = 1000 * Math.SQRT2 * root / Math.PI;
  const solution = modes({...slab, polarization, thickness_nm});
  near(solution.modes.length, 1);
  near(solution.modes[0].u, root);
  near(solution.modes[0].w, root);
  near(solution.modes[0].n_eff, Math.sqrt(1.5));

  // Avoid sampling the TM normal-E discontinuity exactly on a boundary.
  const input = {...slab, polarization, thickness_nm: 1200};
  const x_nm = Array.from({length: 12001}, (_, i) => i - 5999.5);
  const spectrum = modes({...input, x_nm}).modes;
  near(spectrum.length, 3);
  for (const {u, w, order, fields} of spectrum) {
    const factor = polarization === 'TE' ? 1 : 2;
    near(order % 2 ? -u / Math.tan(u) : u * Math.tan(u), factor * w);
    const longitudinal = fields.Hz_A_m || fields.Ez_V_m;
    const sign = order % 2 === 0 ? -1 : 1;
    near(longitudinal[5999][1] / longitudinal[6000][1], sign);
  }

  // Superpose complex forward 1+i and backward -i modes.
  const {E_V_m, H_A_m} = spectrum[0].fields;
  const launch = {x_nm, E_V_m, H_A_m: H_A_m.map(([h]) => [h, 2 * h])};
  const projection = modes({...input, launch});
  near(projection.launch_W_m, 1, 2e-6);
  near(projection.unprojected_net_W_m, 0, 2e-6);
  const [first, ...others] = projection.modes.map(m => m.overlap);
  near(first.forward[0], 1, 2e-6);
  near(first.forward[1], 1, 2e-6);
  near(first.backward[0], 0, 2e-6);
  near(first.backward[1], -1, 2e-6);
  near(first.forward_W_m, 2, 4e-6);
  near(first.backward_W_m, 1, 2e-6);
  for (const other of others) {
    near(other.forward_W_m, 0, 1e-10);
    near(other.backward_W_m, 0, 1e-10);
  }
  const unresolved = modes({...input, thickness_nm: 500.000001});
  if (unresolved.modes.length === 1 && !unresolved.warnings.length) {
    throw new Error('silent loss at cutoff');
  }
  for (const delta of [-1e-4, 1e-4]) {
    near(modes({...input, thickness_nm: 500 + delta}).modes.length, delta > 0 ? 2 : 1);
  }
}

for (const options of [{polarization: 'TEM'}, {n_core: 1}, {wavelength_nm: 0},
  {launch: {x_nm: [0, 1, 1]}}, {x_nm: [NaN]}]) {
  let failed = false;
  try {
    modes({...slab, thickness_nm: 350, polarization: 'TE', ...options});
  } catch (e) {
    failed = e instanceof TypeError || e instanceof RangeError;
  }
  if (!failed) throw new Error('invalid input accepted');
}
