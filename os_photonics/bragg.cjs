'use strict';

const ports = require('./ports.cjs');
const power = ([a,b]) => a*a+b*b;
const phase = z => power(z)<1e-28 ? null : Math.atan2(z[1],z[0]);

// F' = i delta F + i kappa B, B' = -i conj(kappa) F - i delta B.
// Convert the constant-generator exponential to scattering parameters
// before joining sections. Remove cosh(x) analytically in the stopband.
function section(part) {
  const {length_nm,detuning_rad_m:delta,kappa_m_inv:kappa} = part;
  if ('alpha_power_m_inv' in part || 'loss_dB' in part) {
    throw new RangeError('lossy sections are unsupported');
  }
  const k = typeof kappa === 'number' ? [kappa,0] : kappa;
  if (!Number.isFinite(length_nm) || length_nm<0 || !Number.isFinite(delta) ||
      !Array.isArray(k) || k.length!==2 || !k.every(Number.isFinite)) {
    throw new RangeError('require nonnegative length_nm, real detuning_rad_m and real or complex kappa_m_inv');
  }
  const length = length_nm*1e-9;
  const coupling = Math.hypot(...k), detuning = Math.abs(delta);
  const x = length*Math.sqrt(Math.abs(coupling-detuning))*Math.sqrt(coupling+detuning);
  if (!Number.isFinite(x)) throw new RangeError('unresolved coupling scale');
  let C = 1, H = length, scale = 1;
  if (coupling>detuning && x>0) {
    H = length*(Math.tanh(x)/x);
    const decay = Math.exp(-x);
    scale = 2*decay/(1+decay*decay);
  } else if (detuning>coupling && x>0) {
    if (x*Number.EPSILON>=1) throw new RangeError('unresolved passband phase');
    C = Math.cos(x);
    H = length*(Math.sin(x)/x);
  }

  // At either band edge the generator squares to zero: H = length.
  const q = delta*H;
  const mag = Math.hypot(C,q);
  function divide(a,b) {
    const u = a/mag, v = b/mag;
    return [u*(C/mag)-v*(q/mag),u*(q/mag)+v*(C/mag)];
  }
  const t = divide(scale,0);
  const left = divide(k[1]*H,k[0]*H);
  const right = divide(-k[1]*H,k[0]*H);
  return {S:[[left,t],[t,right]],source:'lossless Bragg coupled-mode section'};
}

module.exports = function bragg(input) {
  const {wavelength_nm,basis,sections,side='left',tolerance} = input;
  if (!Array.isArray(sections) || !sections.length || !['left','right'].includes(side)) {
    throw new RangeError('require ordered sections and side left or right');
  }
  const incident = side==='left' ? [[1,0],[0,0]] : [[0,0],[1,0]];
  const response = ports({wavelength_nm,basis,incident,tolerance,sections:sections.map(section)});
  const {S,components,reciprocal,unitary,unitarity_error,reciprocity_error} = response;
  const [r,t] = side==='left' ? [S[0][0],S[1][0]] : [S[1][1],S[0][1]];
  const R = power(r), T = power(t);
  return {
    method:'lossless-single-mode-bragg',wavelength_nm,basis,side,S,r,t,R,T,
    r_phase_rad:phase(r),t_phase_rad:phase(t),balance_error:1-R-T,
    reciprocal,unitary,unitarity_error,reciprocity_error,components
  };
};
