'use strict';

const materials = require('./materials.cjs');
const positive = x => Number.isFinite(x) && x>0;
const fraction = x => Number.isFinite(x) && x>=0 && x<=1;
const power = ([a,b]) => a*a+b*b;
const phase = z => power(z)<1e-28 ? null : Math.atan2(z[1],z[0]);

function groupIndex(spec,w,n) {
  if (spec?.model) return materials.analytic(spec,w).group_index;
  if (!spec?.samples) return n;
  const rows = spec.samples;
  const j = rows.findIndex(row => row[0]>=w);
  const slope = i => (rows[i][1]-rows[i-1][1])/(rows[i][0]-rows[i-1][0]);
  // No extrapolated group velocity or implicit choice of one-sided slope.
  if (j<=0 || (rows[j][0]===w && (j===rows.length-1 || slope(j)!==slope(j+1)))) return null;
  return n-w*slope(j);
}

module.exports = function ring(input) {
  const {wavelengths_nm,length_nm,n_eff,coupling_power:K,drop_coupling_power:J=0,
    alpha_power_m_inv:alpha=0,input_W=1,critical_tolerance=1e-10} = input;
  if (!Array.isArray(wavelengths_nm) || !wavelengths_nm.length || !wavelengths_nm.every(positive) ||
      !positive(length_nm) || !fraction(K) || !fraction(J) || !positive(input_W) ||
      !Number.isFinite(alpha) || alpha<0 || !Number.isFinite(critical_tolerance) || critical_tolerance<0) {
    throw new RangeError('need positive wavelength, circumference and input power, nonnegative loss and couplings in [0,1]');
  }
  const L = length_nm*1e-9;
  const t = Math.sqrt(1-K), u = Math.sqrt(1-J);
  const samples = wavelengths_nm.map(wavelength_nm => {
    const [n,k] = materials.indexAt(n_eff,wavelength_nm);
    const ng = groupIndex(n_eff,wavelength_nm,n);
    const round_trip_s = positive(ng) ? L*ng/299792458 : null;
    const attenuation = alpha+4*Math.PI*k*1e9/wavelength_nm;
    const depth = attenuation*L/2;
    const turns = n*length_nm/wavelength_nm;
    if (!Number.isFinite(depth) || !Number.isSafeInteger(Math.round(turns))) {
      throw new RangeError('unresolved ring length or phase');
    }
    const nearest_order = Math.round(turns);
    const detuning_rad = 2*Math.PI*(turns-nearest_order);
    const phase_scale_rad = 2*Math.PI*turns*Number.EPSILON;
    const halfSign = nearest_order%2===0 ? 1 : -1;
    const c = Math.cos(detuning_rad/2), s = Math.sin(detuning_rad/2);
    const a = Math.exp(-depth);
    const critical_coupling_power = -Math.expm1(Math.log1p(-J)-2*depth);
    const mismatch = K-critical_coupling_power;
    const loop = t*u*a;
    // Avoid cancellation of 1-loop and t-u*a near critical coupling.
    const gap = -Math.expm1((Math.log1p(-K)+Math.log1p(-J))/2-depth);
    const real = gap+2*loop*s*s, imag = -2*loop*s*c;
    const magnitude = Math.hypot(real,imag);
    const ratio = (x,y) => [
      (x/magnitude)*(real/magnitude)+(y/magnitude)*(imag/magnitude),
      (y/magnitude)*(real/magnitude)-(x/magnitude)*(imag/magnitude)
    ];
    const meta = {wavelength_nm,index:[n,k],group_index:ng,round_trip_s,
      local_fsr_Hz:round_trip_s===null ? null : 1/round_trip_s,
      alpha_power_m_inv:attenuation,nearest_order,detuning_rad,phase_scale_rad,
      round_trip_power:a*a,feedback_amplitude:loop,denominator_magnitude:magnitude,
      critical_coupling_power,coupling_mismatch:mismatch,
      regime:K===0 ? 'decoupled' : critical_coupling_power===0 ? 'overcoupled' : Math.abs(mismatch)<=critical_tolerance ?
        'critical' : mismatch>0 ? 'overcoupled' : 'undercoupled'};
    if (K>0 && magnitude<=phase_scale_rad*loop) return {...meta,status:'unresolved_phase'};

    const ring_after_bus = K===0 ? [0,0] : ratio(0,Math.sqrt(K));
    const direct = t+u*a<0.5 ? t-u*a : -mismatch/(t+u*a);
    const through = K===0 ? [1,0] : ratio(direct+2*u*a*s*s,-2*u*a*s*c);
    const dropScale = -Math.sqrt(K)*Math.sqrt(J)*Math.exp(-depth/2)*halfSign;
    const drop = K===0 ? [0,0] : ratio(dropScale*c,dropScale*s);
    const buildup = power(ring_after_bus);
    const through_power = power(through), drop_power = power(drop);
    const lostHalf = -Math.expm1(-depth);
    const loss_power = buildup*lostHalf*(1+(1-J)*a);
    // Uniform propagation and group velocity as the energy velocity.
    const meanPower = input_W*buildup*(depth===0 ? 1 : lostHalf/depth)*(1+(1-J)*a)/2;
    if (![through_power,drop_power,buildup,loss_power,meanPower].every(Number.isFinite)) {
      throw new RangeError('unresolved ring response');
    }
    return {...meta,status:'solved',through,drop,ring_after_bus,buildup,
      through_phase_rad:phase(through),drop_phase_rad:phase(drop),
      through_power,drop_power,loss_power,balance_error:1-through_power-drop_power-loss_power,
      circulating_W:input_W*buildup,lost_W:input_W*loss_power,
      stored_energy_J:round_trip_s===null ? null : meanPower*round_trip_s};
  });
  return {method:'single-traveling-wave-ring',length_nm,input_W,coupling_power:K,
    drop_coupling_power:J,critical_tolerance,samples};
};
