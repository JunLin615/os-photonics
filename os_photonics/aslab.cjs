'use strict';

const Z0 = 376.730313668;
const positive = x => Number.isFinite(x) && x>0;
const squareDifference = (a,b) => (a-b)*(a+b);

// Full-thickness phase condition with the two independent decay constants.
module.exports = function aslab(input) {
  const {wavelength_nm,n_core:c,n_bottom:b,n_top:t,thickness_nm,polarization,x_nm=[]} = input;
  if (![wavelength_nm,c,b,t,thickness_nm].every(positive) || c<=Math.max(b,t) ||
      !['TE','TM'].includes(polarization) || !Array.isArray(x_nm) || !x_nm.every(Number.isFinite)) {
    throw new RangeError('need TE or TM, finite samples, positive scales and core above both real claddings');
  }
  const te = polarization==='TE';
  const d = thickness_nm*1e-9, k = 2e9*Math.PI/wavelength_nm;
  const high = Math.max(b,t);
  const span = Math.sqrt(squareDifference(c,high));
  const V = k*d*span;
  const f = n => te ? 1 : (c/n)**2;
  if (!positive(V) || !positive(f(Math.min(b,t))) || V>4096*Math.PI ||
      Math.ceil(V/Math.PI)*x_nm.length>1e6) throw new RangeError('unresolved scale or too many modes/samples');

  // n_eff² = high² + span² sin²(theta), h = k span cos(theta).
  function state(theta) {
    const y = span*Math.sin(theta);
    const h = k*span*Math.cos(theta);
    const decay = n => k*Math.hypot(y,Math.sqrt(squareDifference(high,n)));
    const bottom = decay(b), top = decay(t);
    const phiB = Math.atan2(f(b)*bottom,h);
    const phiT = Math.atan2(f(t)*top,h);
    return {h,bottom,top,phiB,phiT,n_eff:Math.hypot(high,y)};
  }
  const edge = state(0);
  const shift = edge.phiB+edge.phiT;
  const cutoff = order => (shift+order*Math.PI)/(k*span)*1e9;
  const count = Math.max(0,Math.ceil((V-shift)/Math.PI));
  const warnings = [], modes = [];
  const nearest = Math.max(0,Math.round((V-shift)/Math.PI));
  if (Math.abs(V-shift-nearest*Math.PI)<=1e-12*Math.max(1,V)) {
    warnings.push('Near cutoff for order '+nearest+'. Check sensitivity to material and thickness precision.');
  }
  for (let order=0;order<count;order++) {
    const residual = theta => {
      const {phiB,phiT} = state(theta);
      return V-order*Math.PI-2*V*Math.sin(theta/2)**2-phiB-phiT;
    };
    let lo = 0, hi = Math.PI/2;
    for (let j=0;j<90;j++) {
      const mid = (lo+hi)/2;
      if (residual(mid)>0) lo=mid;
      else hi=mid;
    }
    const theta = (lo+hi)/2;
    const {h,bottom,top,phiB,phiT,n_eff} = state(theta);
    if (!(n_eff>high && n_eff<c)) {
      warnings.push('Excluded unresolved order '+order+' at index precision limit.');
      continue;
    }

    // Shape reduces to the symmetric solver's cos/sin convention when b=t.
    const odd = order%2===1;
    const offset = (phiT-phiB)/2;
    const shape = odd ? Math.sin : Math.cos;
    const weight = n => te ? n_eff/Z0 : Z0*n_eff/(n*n);
    const core = weight(c)*(d/2+(Math.sin(2*phiB)+Math.sin(2*phiT))/(4*h));
    const low = weight(b)*Math.cos(phiB)**2/(2*bottom);
    const up = weight(t)*Math.cos(phiT)**2/(2*top);
    const total = core+low+up;
    const scale = Math.sqrt(2/total);
    if (!positive(scale)) throw new RangeError('unresolved normalization');
    const fields = {E_V_m:[],H_A_m:[],[te ? 'Hz_A_m' : 'Ez_V_m']:[]};
    for (const x of x_nm) {
      const outside = Math.abs(x)>thickness_nm/2;
      const n = outside ? (x<0 ? b : t) : c;
      let value, derivative;
      if (outside) {
        const decay = x<0 ? bottom : top;
        value = shape(offset+Math.sign(x)*h*d/2)*
          Math.exp(-decay*(Math.abs(x)-thickness_nm/2)*1e-9);
        derivative = -Math.sign(x)*decay*value;
      } else {
        const angle = offset+h*x*1e-9;
        value = shape(angle);
        derivative = h*(odd ? Math.cos(angle) : -Math.sin(angle));
      }
      fields.E_V_m.push([scale*value*(te ? 1 : weight(n)),0]);
      fields.H_A_m.push([scale*value*(te ? -weight(n) : 1),0]);
      if (te) fields.Hz_A_m.push([0,-scale*derivative/(k*Z0)]);
      else fields.Ez_V_m.push([0,scale*Z0*derivative/(k*n*n)]);
    }
    modes.push({
      order,n_eff,beta_rad_m:k*n_eff,cutoff_thickness_nm:cutoff(order),
      residual_rad:residual(theta),core_transverse_rad_m:h,
      bottom_decay_m_inv:bottom,top_decay_m_inv:top,
      bottom_fraction:low/total,core_fraction:core/total,top_fraction:up/total,fields
    });
  }
  return {method:'asymmetric-slab-angle-bisection',polarization,wavelength_nm,thickness_nm,
    n_core:c,n_bottom:b,n_top:t,x_nm,normalization_W_m:1,modes,warnings,
    fundamental_cutoff_nm:cutoff(0),next_cutoff_nm:cutoff(count)};
};
