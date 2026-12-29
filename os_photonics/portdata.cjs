'use strict';

const multiport = require('./multiport.cjs');
const finite = Number.isFinite;
const positive = x => finite(x) && x>0;
const nonnegative = x => finite(x) && x>=0;
const named = x => typeof x==='string' && x.trim().length>0;
const complex = z => Array.isArray(z) && z.length===2 && z.every(finite);

// Identity launches give exactly the supplied columns. Reuse the modal
// singular-value diagnostics without interpreting them as calibration data.
function inspect(S,channels,wavelength_nm,source,tolerance) {
  const trials = channels.map((_,j) => ({
    incident:channels.map((_,i) => [Number(i===j),0]),outgoing:S.map(row => row[j])
  }));
  const {max_power_gain,min_power_gain,reciprocity_error,unitarity_error,
    worst_incident,passive,reciprocal,unitary} = multiport({channels,wavelength_nm,source,tolerance,trials});
  return {max_power_gain,min_power_gain,reciprocity_error,unitarity_error,
    worst_incident,passive,reciprocal,unitary};
}

module.exports = function portdata(input) {
  const {channels,source,propagation_source,reference_planes_nm:old,
    target_planes_nm:target,outward_sign:sign,tolerance=1e-10} = input;
  const n = channels?.length;
  const vector = (v,test) => Array.isArray(v) && v.length===n && v.every(test);
  if (!vector(channels,named) || n<1 || n>32 || new Set(channels).size!==n ||
      !vector(old,finite) || !vector(target,finite) || !vector(sign,x => x===1 || x===-1) ||
      !named(source) || !named(propagation_source) || !nonnegative(tolerance)) {
    throw new TypeError('require 1..32 distinct channels, both sources, reference and target planes and outward signs');
  }
  const table = input.samples!==undefined;
  if (table && (!Array.isArray(input.samples) || !input.samples.length ||
      input.S!==undefined || input.wavelength_nm!==undefined)) {
    throw new TypeError('use either single S with wavelength_nm or a nonempty samples array');
  }
  const extension_nm = old.map((z,j) => sign[j]*(target[j]-z));
  const common = {method:'matched-port-reference-shift',source,propagation_source,channels,
    input_kind:input.kind ?? input.input_kind ?? null,
    original_planes_nm:old,reference_planes_nm:target,outward_sign:sign,extension_nm,tolerance};

  function shift(row,j) {
    const {S,wavelength_nm} = row;
    if (!positive(wavelength_nm) || (j && wavelength_nm<=input.samples[j-1].wavelength_nm) ||
        !vector(S,r => vector(r,complex))) {
      throw new TypeError('need increasing positive wavelengths and square complex power-wave S');
    }
    if (table) {
      for (const key of ['channels','source','propagation_source','reference_planes_nm',
        'target_planes_nm','outward_sign','kind']) {
        if (key in row && JSON.stringify(row[key])!==JSON.stringify(input[key])) {
          throw new RangeError('inconsistent row metadata: '+key);
        }
      }
    }
    function values(name,required=false) {
      const v = row[name]===undefined ? input[name] : row[name];
      if (v===undefined && !required) return Array(n).fill(0);
      if (!vector(v,required ? positive : nonnegative)) throw new RangeError('invalid '+name);
      return v;
    }
    const beta = values('beta_rad_m',true);
    const alpha = values('alpha_power_m_inv');
    const db = values('beta_error_rad_m');
    const da = values('alpha_error_power_m_inv');
    const dl = values('extension_error_nm');
    const absolute_error = row.absolute_error===undefined ? input.absolute_error : row.absolute_error;
    if (absolute_error!==undefined && !nonnegative(absolute_error)) {
      throw new RangeError('absolute_error must be a nonnegative complex-distance bound');
    }
    const factors = extension_nm.map((value,k) => {
      const length = value*1e-9, error = dl[k]*1e-9;
      const phase = beta[k]*length;
      const log = -alpha[k]*length/2;
      const phase_error = beta[k]*error + db[k]*(Math.abs(length)+error);
      const log_error = (alpha[k]*error + da[k]*(Math.abs(length)+error))/2;
      if (![phase,log,phase_error,log_error].every(finite) || Math.abs(phase)*Number.EPSILON>=1) {
        throw new RangeError('unresolved propagation scale or phase');
      }
      return {phase_rad:phase,log_amplitude:log,phase_error_rad:phase_error,log_error};
    });
    const pairs = factors.map((a,i) => factors.map((b,k) => {
      const phase = a.phase_rad+b.phase_rad;
      const phaseBound = a.phase_error_rad+b.phase_error_rad;
      const logBound = a.log_error+b.log_error;
      const gain = Math.exp(a.log_amplitude+b.log_amplitude);
      const [r,q] = S[i][k];
      const c = Math.cos(phase), s = Math.sin(phase);
      const z = [gain*(r*c-q*s),gain*(r*s+q*c)];
      // Bound (S+e) exp(deltaLog+i deltaPhase) - S by triangle inequality.
      const error = absolute_error===undefined ? null : gain*(absolute_error*Math.exp(logBound)
        + Math.hypot(r,q)*(Math.expm1(logBound)+Math.min(2,phaseBound)));
      if (Math.abs(phase)*Number.EPSILON>=1 || !positive(gain) || !complex(z) || !finite(phaseBound) || !finite(logBound) ||
          (error!==null && !finite(error)) || (Math.hypot(r,q)>0 && Math.hypot(...z)===0)) {
        throw new RangeError('unresolved propagation, data or error scale');
      }
      return {gain,z,error};
    }));
    const matrix = key => pairs.map(r => r.map(v => v[key]));
    const shifted = matrix('z'), amplitude_factors = matrix('gain');
    return {
      wavelength_nm,S:shifted,beta_rad_m:beta,alpha_power_m_inv:alpha,factors,
      amplitude_factors,max_amplitude_factor:Math.max(...amplitude_factors.flat()),
      absolute_error_bounds:absolute_error===undefined ? null : matrix('error'),
      before:inspect(S,channels,wavelength_nm,source,tolerance),
      after:inspect(shifted,channels,wavelength_nm,source,tolerance)
    };
  }
  if (table) return {...common,samples:input.samples.map(shift)};
  return {...common,...shift(input,0)};
};
