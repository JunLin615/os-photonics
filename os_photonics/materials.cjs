"use strict";

function check(ok, message) {
  if (!ok) throw new RangeError(message);
}

function index(n) {
  const pair = typeof n === "number" ? [n,0] : n;
  check(Array.isArray(pair) && pair.length===2 && pair.every(Number.isFinite)
    && pair[0]>0 && pair[1]>=0, "expected passive index n>0, k>=0");
  return pair;
}

// Only private immutable copies are reusable. A caller may edit or
// reorder an input array between solves, even in a long-running worker.
const checked = new WeakSet();
function validate(rows) {
  rows.forEach(([x,n,k],i) => {
    index([n,k]);
    check(Number.isFinite(x) && x>0 && (!i || x>rows[i-1][0]), "unordered wavelengths");
  });
}
function prepare(spec) {
  if (spec?.model || !Array.isArray(spec?.samples) || checked.has(spec.samples)) return spec;
  const rows = Object.freeze(spec.samples.map(([w,n,k])=>Object.freeze([w,n,k])));
  validate(rows);
  checked.add(rows);
  return {...spec,samples:rows};
}

function prepareStack(stack) {
  const result={...stack};
  for(const key of ["incident_n","substrate_n","exit_n"])
    if(stack[key]!==undefined) result[key]=prepare(stack[key]);
  for(const key of ["layers","back_layers"])
    if(stack[key]!==undefined) result[key]=stack[key].map(l=>({...l,n:prepare(l.n)}));
  return result;
}

// Piecewise linear interpolation of n and k in vacuum wavelength.
function material(spec, w) {
  check(Number.isFinite(w) && w>0,"positive vacuum wavelength required");
  if (spec?.model==="temperature") return temperature(spec,w).index;
  if (spec?.model) return analytic(spec,w).index;
  if (!spec?.samples) return index(spec);
  const rows = spec.samples;
  check(typeof spec.source==="string" && spec.source.trim() && Array.isArray(rows)
    && rows.length>0, "material needs source and samples");
  if (!checked.has(rows)) validate(rows);
  check(w>=rows[0][0] && w<=rows.at(-1)[0], "outside material table");
  let low=0,j=rows.length-1;
  while (low<j) {
    const mid=Math.floor((low+j)/2);
    if(rows[mid][0]<w) low=mid+1;
    else j=mid;
  }
  const [x,n,k] = rows[j];
  if (x===w) return [n,k];
  const [u,a,b] = rows[j-1];
  return [a+(n-a)*(w-u)/(x-u), b+(k-b)*(w-u)/(x-u)];
}

function temperature(spec,w) {
  check(Object.keys(spec).every(k=>["model","thermal_index","temperature_K"].includes(k)),
    "Specify temperature and thermal_index only");
  const {n,thermal_sample}=require("./thermalindex.cjs")(spec.thermal_index,w,spec.temperature_K);
  return {index:index(n),thermal_sample};
}

function lorentzTerm(term,w) {
  check(Array.isArray(term) && term.length===3 && term.every(x=>Number.isFinite(x)&&x>0),
    "Lorentz needs positive [strength,resonance_nm,gamma_over_omega0]");
  const [f,w0,g] = term;
  const ratio = w0/w, a = 1-ratio*ratio, b = g*ratio;
  return [f*a/(a*a+b*b),f*b/(a*a+b*b)];
}

function analytic(spec,w) {
  const {model,source,valid_nm,terms,epsilon_inf=1} = spec;
  check(typeof source==="string" && source.trim() && !spec.samples &&
    Array.isArray(valid_nm) && valid_nm.length===2 && valid_nm.every(Number.isFinite) &&
    valid_nm[0]>0 && valid_nm[0]<valid_nm[1] && w>=valid_nm[0] && w<=valid_nm[1],
    "source and valid wavelength range required");
  check(Number.isFinite(epsilon_inf) && epsilon_inf>0 && Array.isArray(terms)
    && terms.length>0,"expected positive background permittivity and oscillator terms");
  let real = epsilon_inf, imag = 0, derivative = 0;
  for (const term of terms) {
    check(Array.isArray(term) && term.every(Number.isFinite),"invalid oscillator");
    if (model==="sellmeier") {
      const [B,C] = term;
      check(term.length===2 && !(C>=valid_nm[0]**2 && C<=valid_nm[1]**2),
        "Sellmeier needs [B,C_nm2] with poles outside valid_nm");
      const denom = w*w-C;
      real += B*w*w/denom;
      derivative -= 2*B*w*C/(denom*denom);
    } else {
      check(model==="lorentz","unrecognized material model");
      const [re,im] = lorentzTerm(term,w);
      real += re;
      imag += im;
    }
  }
  const h = Math.hypot(real,imag);
  const root = Math.sqrt((h+Math.abs(real))/2);
  const pair = index(real>=0 ? [root,imag/(2*root)] : [imag/(2*root),root]);
  const slope = model==="sellmeier" ? derivative/(2*pair[0]) : null;
  return {index:pair,dn_per_nm:slope,group_index:slope===null ? null : pair[0]-w*slope};
}

module.exports = function materials({material:spec,wavelengths_nm}) {
  check(Array.isArray(wavelengths_nm) && wavelengths_nm.length, "missing wavelengths");
  spec=prepare(spec);
  return {samples:wavelengths_nm.map(wavelength_nm=>{
    check(Number.isFinite(wavelength_nm) && wavelength_nm>0,"invalid vacuum wavelength");
    const result = spec?.model==="temperature" ? temperature(spec,wavelength_nm) :
      spec?.model ? analytic(spec,wavelength_nm) : {index:material(spec,wavelength_nm)};
    const [n,k] = result.index;
    return {wavelength_nm,...result,epsilon_r:[n*n-k*k,2*n*k],
      alpha_power_m_inv:4*Math.PI*k*1e9/wavelength_nm};
  })};
};
module.exports.prepareStack = prepareStack;
module.exports.indexAt = material;
module.exports.lorentzTerm = lorentzTerm;
module.exports.analytic = analytic;

module.exports.label = function label({material_id,material}) {
  if (material_id!==undefined && material!==undefined && material_id!==material)
    throw new RangeError('Conflicting material_id and material labels')
  return material_id===undefined ? material : material_id
}

// A passive reciprocal susceptibility sum. The real and imaginary
// parts need not have a common principal frame.
module.exports.resonances = function resonances(spec,w) {
  const positive=x=>Number.isFinite(x)&&x>0
  const {source,valid_nm:range,epsilon_inf:bg,terms}=spec
  if(!(typeof source==='string'&&source.trim()&&positive(bg)&&
       Array.isArray(range)&&range.length===2&&range.every(positive)&&
       range[0]<range[1]&&range[0]<=w&&w<=range[1]&&
       Array.isArray(terms)&&terms.length&&terms.length<=32))
    throw Error('Expected sourced oriented resonances within valid_nm')
  return terms.map(({axis,term})=>{
    if(!(Array.isArray(axis)&&axis.length===3&&axis.every(Number.isFinite)&&positive(Math.hypot(...axis))))
      throw Error('Expected a real oscillator axis')
    const chi=lorentzTerm(term,w)
    if(!chi.every(Number.isFinite)||!positive(chi[1]))throw Error('Unresolved resonance')
    return {a:axis.map(v=>v/Math.hypot(...axis)),chi}
  })
};
