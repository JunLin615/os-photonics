'use strict';

const finite = Number.isFinite;
const named = s => typeof s === 'string' && s.trim().length > 0;
const pair = v => Array.isArray(v) && v.length === 2 && v.every(finite);
const array = (n,f) => Array.from({length:n},(_,i) => f(i));
const flatten = row => row.map(v => v[0]).concat(row.map(v => v[1]));
const unpack = v => array(v.length/2,i => [v[i],v[i + v.length/2]]);

function dot(x,y) {
  let s = 0;
  for (let i=0;i<x.length;i++) s += x[i]*y[i];
  return s;
}

// Real representation [Re A, -Im A; Im A, Re A] by columns.
// Each complex singular value occurs twice.
function columns(rows) {
  const n = rows[0].length;
  return array(2*n, j => {
    const real = rows.map(row => row[j%n][0]);
    const imag = rows.map(row => row[j%n][1]);
    return j < n ? real.concat(imag) : imag.map(x => -x).concat(real);
  });
}

function rotate(a,b,c,s) {
  for (let i=0;i<a.length;i++) {
    const x = a[i], y = b[i];
    a[i] = c*x - s*y;
    b[i] = s*x + c*y;
  }
}

// One-sided Jacobi SVD. Rotate A directly to avoid solving normal equations.
// The resulting columns u are scaled by their singular values.
function decompose(rows) {
  const u = columns(rows);
  const n = u.length;
  const v = array(n, j => array(n, i => Number(i === j)));
  const scale = Math.max(...u.map(x => Math.sqrt(dot(x,x))));
  if (!finite(scale)) throw new RangeError('unresolved matrix scale');
  const tiny = scale * Number.EPSILON;
  for (let sweep=0;sweep<80;sweep++) {
    let changed = false;
    for (let i=0;i<n;i++) {
      for (let j=i+1;j<n;j++) {
        const a = dot(u[i],u[i]), b = dot(u[j],u[j]), h = dot(u[i],u[j]);
        if (Math.sqrt(Math.min(a,b)) <= tiny ||
            Math.abs(h) <= 16*Number.EPSILON*Math.sqrt(a)*Math.sqrt(b)) continue;
        const tau = (b-a)/(2*h);
        const t = (tau < 0 ? -1 : 1)/(Math.abs(tau) + Math.hypot(1,tau));
        const c = 1/Math.hypot(1,t);
        rotate(u[i],u[j],c,t*c);
        rotate(v[i],v[j],c,t*c);
        changed = true;
      }
    }
    if (!changed) {
      return u.map((x,i) => ({u:x,v:v[i],sigma:Math.sqrt(dot(x,x))}))
        .sort((a,b) => b.sigma - a.sigma);
    }
  }
  throw new RangeError('Jacobi SVD did not converge');
}

function predict(S,x) {
  return S.map(row => {
    let real = 0, imag = 0;
    row.forEach(([a,b],i) => {
      const [c,d] = x[i];
      real += a*c - b*d;
      imag += a*d + b*c;
    });
    return [real,imag];
  });
}

module.exports = function multiport(input) {
  const {channels,trials,source,wavelength_nm,tolerance=1e-10} = input;
  if (!named(source) || !finite(wavelength_nm) || wavelength_nm <= 0 ||
      !finite(tolerance) || tolerance < 0 || !Array.isArray(channels) ||
      !channels.every(named) || new Set(channels).size !== channels.length) {
    throw new TypeError('require source, wavelength_nm, distinct channel labels and nonnegative tolerance');
  }
  const n = channels.length;
  const valid = row => Array.isArray(row) && row.length === n && row.every(pair);
  if (n < 1 || n > 32 || !Array.isArray(trials) || trials.length < n ||
      !trials.every(t => valid(t?.incident) && valid(t?.outgoing))) {
    throw new RangeError('need 1 to 32 channels and at least one complex trial per channel');
  }

  // Trials are rows of X and Y. Fit Y = X S^T without conjugating X.
  const design = decompose(trials.map(t => t.incident));
  const largest = design[0].sigma, smallest = design.at(-1).sigma;
  const rank_floor = Number.EPSILON * 2 * trials.length;
  if (!(smallest > largest * rank_floor)) {
    throw new RangeError('incident trials are rank deficient or unresolved');
  }
  const S = array(n,k => {
    const y = flatten(trials.map(t => t.outgoing[k]));
    const coeff = design.map(d => dot(d.u,y)/d.sigma/d.sigma);
    return unpack(array(2*n,j => dot(coeff,design.map(d => d.v[j]))));
  });

  let outputPower = 0;
  const residuals_W_m = trials.map(({incident,outgoing}) => {
    const y = flatten(outgoing);
    outputPower += dot(y,y);
    const error = flatten(predict(S,incident)).map((x,i) => x-y[i]);
    return dot(error,error);
  });
  const residual_W_m = residuals_W_m.reduce((a,b) => a+b,0);
  const spectrum = decompose(S);
  const max_power_gain = spectrum[0].sigma**2;
  const min_power_gain = spectrum.at(-1).sigma**2;
  const unitarity_error = Math.max(Math.abs(max_power_gain-1),Math.abs(min_power_gain-1));
  let reciprocity_error = 0;
  S.forEach((row,i) => row.forEach(([r,q],j) => {
    reciprocity_error = Math.max(reciprocity_error, Math.hypot(r-S[j][i][0],q-S[j][i][1]));
  }));
  if (![outputPower,residual_W_m,max_power_gain,reciprocity_error].every(finite)) {
    throw new RangeError('unresolved response or residual');
  }
  return {
    method:'complex-power-wave-least-squares', channels, source, wavelength_nm, S,
    condition_number:largest/smallest, rank_floor,
    residual_W_m, residuals_W_m,
    relative_residual:outputPower === 0 ? null : Math.sqrt(residual_W_m/outputPower),
    worst_incident:unpack(spectrum[0].v), max_power_gain, min_power_gain,
    reciprocity_error, unitarity_error, tolerance,
    reciprocal:reciprocity_error <= tolerance, unitary:unitarity_error <= tolerance,
    passive:max_power_gain <= 1+tolerance
  };
};
