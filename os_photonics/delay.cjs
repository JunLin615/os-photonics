'use strict';
const film = require('./film.cjs');

const tauC = 2 * Math.PI * 299.792458; // nm/fs, from exact SI c
const offsets = [-1, -0.5, 0, 0.5, 1, Math.SQRT1_2];

// Relative phase wrapped to [-pi,pi] without subtracting absolute phases.
function advance([a,b],[c,d]) {
  return Math.atan2(a*d-b*c, a*c+b*d);
}

function estimate(points, key, h, floor, crossesKnot) {
  const z = points.map(p => p[key]);
  const min_amplitude = Math.min(...z.map(pair => Math.hypot(...pair)));
  const unresolved = status => ({status, min_amplitude, gd_fs:null, gdd_fs2:null});
  if (min_amplitude === 0 || min_amplitude < floor) return unresolved('undefined_phase');
  if (crossesKnot) return unresolved('material_knot');

  const [a,b,c,d,e,probe] = z;
  const increments = [advance(a,b), advance(b,c), advance(c,d), advance(d,e)];
  // Keep a half-cycle margin on the coarse differences. An off-grid
  // sample can also expose whole turns hidden by commensurate steps.
  const probeResidual = advance(c,probe) - Math.SQRT1_2*advance(c,e);
  if (Math.max(...increments.map(Math.abs), Math.abs(probeResidual)) >= Math.PI/2)
    return unresolved('phase_step_too_large');

  function centered(lo,hi,step) {
    const left = advance(lo,c), right = advance(c,hi);
    return {gd_fs:(right+left)/(2*step), gdd_fs2:(right-left)/(step*step)};
  }
  const coarse = centered(a,e,h), fine = centered(b,d,h/2);
  const difference = {
    gd_fs:Math.abs(fine.gd_fs-coarse.gd_fs),
    gdd_fs2:Math.abs(fine.gdd_fs2-coarse.gdd_fs2)
  };
  if (!Object.values(difference).every(Number.isFinite)) return unresolved('numerical_failure');
  return {status:'sampled', min_amplitude, ...fine, coarse, difference};
}

module.exports = function delay(input) {
  const {wavelength_nm:w, relative_step=0.001, amplitude_floor=1e-14} = input;
  if (!Number.isFinite(w) || w <= 0 || !Number.isFinite(relative_step)
      || relative_step <= 0 || relative_step >= 1
      || !Number.isFinite(amplitude_floor) || amplitude_floor < 0)
    throw Error('positive wavelength, 0 < relative_step < 1 and nonnegative amplitude_floor required');
  const omega = tauC/w, h = relative_step*omega;
  if(input.method==="local"){
    if(!Number.isFinite(omega)||!(omega>0))throw Error("Invalid carrier")
    if(["back_layers","substrate_thickness_nm","exit_n","coherence","alpha_power_m_inv"]
        .some(k=>input[k]!==undefined))throw Error("Local delay requires a single front stack")
    const center=film(input)
    const derivatives=require('./delayjet.cjs')(input,center,omega,amplitude_floor)
    return {method:"local",omega_rad_per_fs:omega,amplitude_floor,
      samples:[{wavelength_nm:w,r:center.r,t:center.t}],...derivatives}
  }
  if(input.method!==undefined&&input.method!=="sampled")throw Error("Unknown delay method")
  const wavelengths = offsets.map(s => w/(1+s*relative_step));
  if (!Number.isFinite(omega+h) || !(h > 0) || new Set(wavelengths).size !== offsets.length)
    throw Error('unresolved frequency step');
  const samples = wavelengths.map(wavelength_nm => {
    const {r,t} = film({...input,wavelength_nm});
    return {wavelength_nm,r,t};
  });
  // Piecewise-linear n,k tables can have discontinuous derivatives at
  // internal knots. Avoid reporting a stencil average as a local value.
  const materials = [input.incident_n,input.substrate_n,...(input.layers ?? []).map(l => l.n)];
  const crossesKnot = materials.some(m => m?.samples?.some(([x]) =>
    x > wavelengths[4] && x < wavelengths[0]));
  const evaluate = key => estimate(samples,key,h,amplitude_floor,crossesKnot);
  return {omega_rad_per_fs:omega, coarse_step_rad_per_fs:h, amplitude_floor,
    samples, r:evaluate('r'), t:evaluate('t')};
};
