'use strict';

// One propagating power-normalized channel at each reference plane.
// Matrix rows are outgoing left/right, columns incoming left/right.
const finite = Number.isFinite;
const positive = x => finite(x) && x > 0;
const pair = x => Array.isArray(x) && x.length === 2;
const complex = x => pair(x) && x.every(finite);
const matrix = x => pair(x) && x.every(row => pair(row) && row.every(complex));
const named = x => typeof x === 'string' && x.trim().length > 0;
const add = ([a,b], [c,d]) => [a+c, b+d];
const sub = ([a,b], [c,d]) => [a-c, b-d];
const mul = ([a,b], [c,d]) => [a*c-b*d, a*d+b*c];
const conj = ([a,b]) => [a,-b];
const norm2 = ([a,b]) => a*a + b*b;
const abs = z => Math.hypot(...z);
const dot = ([a,b], [x,y]) => add(mul(a,x), mul(b,y));
const power = ([a,b]) => norm2(a) + norm2(b);

function diagnostics(S, tolerance) {
  const [[a,b],[c,d]] = S;
  // Hermitian Gram matrix S^* S. Column norms alone miss coherent gain.
  const p = power([a,c]), q = power([b,d]);
  const offset = abs(dot([conj(a),conj(c)], [b,d]));
  const radius = Math.hypot((p-q)/2, offset);
  const center = (p+q)/2;
  const max_power_gain = center + radius;
  const unitarity_error = Math.abs(center-1) + radius;
  const reciprocity_error = abs(sub(b,c));
  if (![max_power_gain,unitarity_error,reciprocity_error].every(finite)) {
    throw new RangeError('unresolved matrix scale');
  }
  return {
    max_power_gain, unitarity_error, reciprocity_error,
    reciprocal: reciprocity_error <= tolerance,
    passive: max_power_gain <= 1+tolerance,
    unitary: unitarity_error <= tolerance
  };
}

function build(part) {
  if (!part || typeof part !== 'object') throw new TypeError('invalid section');
  const propagation = 'beta_rad_m' in part || 'length_nm' in part || 'alpha_power_m_inv' in part;
  if (propagation && 'S' in part) throw new TypeError('ambiguous section');
  if (!propagation) {
    if (!matrix(part.S) || !named(part.source)) {
      throw new TypeError('supply complex 2x2 S and source');
    }
    return part.S;
  }
  const {beta_rad_m: beta, length_nm, alpha_power_m_inv: alpha = 0} = part;
  if (!positive(beta) || !finite(length_nm) || length_nm < 0 || !finite(alpha) || alpha < 0) {
    throw new RangeError('positive beta and nonnegative propagation length and power attenuation required');
  }
  const length = length_nm * 1e-9;
  const phase = beta * length;
  const mag = Math.exp(-0.5 * alpha * length);
  const t = [mag * Math.cos(phase), mag * Math.sin(phase)];
  return [[[0,0],t], [t,[0,0]]];
}

function cascade(A,B) {
  const [[a,b],[c,d]] = A;
  const [[e,f],[g,h]] = B;
  const loop = mul(d,e);
  const denominator = sub([1,0], loop);
  const margin = abs(denominator) / (1 + abs(loop));
  if (!(margin > 32 * Number.EPSILON)) {
    throw new RangeError('singular or unresolved internal feedback');
  }
  const magnitude = abs(denominator);
  const inverse = conj(denominator).map(x => x / magnitude / magnitude);
  const left = mul(b,inverse);
  const right = mul(g,inverse);
  return {
    margin,
    S: [
      [add(a,mul(left,mul(e,c))), mul(left,f)],
      [mul(right,c), add(h,mul(right,mul(d,f)))]
    ]
  };
}

module.exports = function ports(input) {
  const {sections, basis, wavelength_nm, tolerance = 1e-10,
    incident = [[1,0],[0,0]]} = input;
  if (!positive(wavelength_nm) || !named(basis) || !Array.isArray(sections) || !sections.length) {
    throw new TypeError('supply wavelength_nm, common basis and ordered sections');
  }
  if (!pair(incident) || !incident.every(complex) || !finite(tolerance) || tolerance < 0) {
    throw new TypeError('expected two complex incident amplitudes and nonnegative tolerance');
  }

  const components = [];
  let S;
  for (const section of sections) {
    const local = build(section);
    const check = diagnostics(local,tolerance);
    if (S) {
      const joined = cascade(S,local);
      S = joined.S;
      check.feedback_margin = joined.margin;
    } else {
      S = local;
    }
    components.push(check);
  }
  const checks = diagnostics(S,tolerance);
  const outgoing = S.map(row => dot(row,incident));
  const incident_W_m = power(incident);
  const outgoing_W_m = power(outgoing);
  if (!finite(incident_W_m) || !finite(outgoing_W_m)) throw new RangeError('unresolved power');
  return {
    method:'single-channel-star-product', wavelength_nm, basis, tolerance,
    S, components, ...checks, incident, outgoing, incident_W_m, outgoing_W_m,
    missing_W_m: incident_W_m - outgoing_W_m
  };
};
