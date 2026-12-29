'use strict';

const modes = require('./modes.cjs');
const positive = x => Number.isFinite(x) && x>0;
const sinc = x => x===0 ? 1 : Math.sin(x)/x;

module.exports = function radiation(input) {
  const {wavelength_nm,n_core,n_clad,thickness_nm,exit_n,order=0,polarization='TE',
    panels=512,angles_deg=[-60,-30,0,30,60],window_widths_nm=[]} = input;
  if (polarization!=='TE' || !positive(exit_n) || !Number.isInteger(order) || order<0 ||
      !Number.isInteger(panels) || panels<8 || panels>32768 ||
      !Array.isArray(angles_deg) || !angles_deg.every(v => Number.isFinite(v) && Math.abs(v)<=90) ||
      !Array.isArray(window_widths_nm) || !window_widths_nm.every(v => positive(v) && v>thickness_nm)) {
    throw new RangeError('expected TE order, real exit index, 8..32768 panels, angles in [-90,90] and windows wider than core');
  }
  const guide = modes({wavelength_nm,n_core,n_clad,thickness_nm,polarization});
  const mode = guide.modes.find(m => m.order===order);
  if (!mode) throw new RangeError('unavailable guided TE order');
  const {u,w,n_eff} = mode;
  const even = order%2===0;
  const a = thickness_nm/2, k = 2*Math.PI*a/wavelength_nm;
  const b = k*exit_n;
  const pMax = input.p_max ?? Math.max(64,4*b,4*u);
  if (!positive(b) || !positive(pMax) || pMax<=Math.max(b,u)) {
    throw new RangeError('p_max must exceed exit light line and transverse core frequency');
  }

  // t=x/a, p=kx a. Transform the open-guide Helmholtz equation:
  // (p²+w²) F = (u²+w²) F_core. Odd transforms carry an extra -i.
  const edge = even ? Math.cos(u) : Math.sin(u);
  const N = 1+(even ? 1 : -1)*sinc(2*u)+edge*edge/w;
  const normalization = Math.sqrt(2*Math.PI*N);
  const transform = p => (sinc(u-p)+(even ? 1 : -1)*sinc(u+p)) *
    ((u*u+w*w)/(p*p+w*w))/normalization;

  // Normalize by incident guided power of 1 W/m. The imaginary sign
  // follows E cross H* / 2 with exp(-i omega t) and outgoing +z.
  function integrate(n) {
    const dt = Math.PI/(2*n);
    const ds = Math.acosh(pMax/b)/n;
    let radiated_W_m=0, reactive_var_m=0, propagating_norm=0, evanescent_norm=0;
    for (let j=0;j<n;j++) {
      const theta = (j+0.5)*dt;
      const q = b*Math.cos(theta);
      const prop = 2*transform(b*Math.sin(theta))**2*q*dt;
      propagating_norm += prop;
      radiated_W_m += prop*q/(k*n_eff);
      const s = (j+0.5)*ds;
      const decay = b*Math.sinh(s);
      const evan = 2*transform(b*Math.cosh(s))**2*decay*ds;
      evanescent_norm += evan;
      reactive_var_m -= evan*decay/(k*n_eff);
    }
    const result = {radiated_W_m,reactive_var_m,propagating_norm,evanescent_norm};
    if (!Object.values(result).every(Number.isFinite)) throw new RangeError('unresolved spectral integral');
    return result;
  }
  const coarse = integrate(panels), fine = integrate(2*panels);
  const quadrature_delta = Object.fromEntries(Object.keys(fine).map(key =>
    [key,Math.abs(fine[key]-coarse[key])]));
  // For |p| >= P > u, |F_core| <= 2 / ((1-u/P) |p|) before normalization.
  const bound = 2*(u*u+w*w)/((1-u/pMax)*normalization);
  const tail_bounds = {norm:2*bound**2/(5*pMax**5),
    reactive_var_m:bound**2/(2*k*n_eff*pMax**4)};

  function window(width_nm) {
    const B = width_nm/(2*a);
    const step = Math.PI/B;
    const start = even ? 0.5 : 1;
    const terms = Math.floor(pMax/step-start)+1;
    if (terms<1 || terms>65536) throw new RangeError('window needs 1..65536 harmonics');
    let radiated_W_m=0, reactive_var_m=0, captured_norm=0, propagating_terms=0;
    const boundary = edge*Math.exp(-w*(B-1));
    for (let j=0;j<terms;j++) {
      const p = (j+start)*step;
      // Subtract both clipped tails before projecting onto the wall basis.
      const trig = even ? w*Math.cos(p*B)-p*Math.sin(p*B)
        : w*Math.sin(p*B)+p*Math.cos(p*B);
      const clipped = transform(p)-2*boundary*trig/((w*w+p*p)*normalization);
      const weight = 2*step*clipped**2;
      captured_norm += weight;
      const grazing = Math.abs(b-p)<=8*Number.EPSILON*b;
      const flux = grazing ? 0 : weight*Math.sqrt(Math.abs((b-p)*(b+p)))/(k*n_eff);
      if (p<b && !grazing) {
        propagating_terms++;
        radiated_W_m += flux;
      } else {
        reactive_var_m -= flux;
      }
    }
    const outside_norm = boundary**2/(w*N);
    return {width_nm,terms,propagating_terms,captured_norm,outside_norm,
      omitted_norm:1-outside_norm-captured_norm,radiated_W_m,reactive_var_m,
      radiated_delta_W_m:radiated_W_m-fine.radiated_W_m,
      reactive_delta_var_m:reactive_var_m-fine.reactive_var_m};
  }

  const angular = angles_deg.map(angle_deg => {
    const theta = angle_deg*Math.PI/180;
    const p = b*Math.sin(theta), q = b*Math.cos(theta);
    const F = transform(p);
    const density = F*F*q*q/(k*n_eff);
    return {angle_deg,p,F:even ? [F,0] : [0,-F],density_W_m_rad:density,
      normalized_per_rad:fine.radiated_W_m>0 ? density/fine.radiated_W_m : null};
  });
  if (b*Math.PI/(4*panels) >= Math.min(w,1)) {
    guide.warnings.push('Angular sampling may miss narrow spectral features. Refine panels and check Parseval error.');
  }
  return {method:'prescribed-TE-aperture',order,n_eff,exit_n,wavelength_nm,
    aperture_normalization_W_m:1,light_line_p:b,p_max:pMax,panels_used:2*panels,
    ...fine,parseval_error:1-fine.propagating_norm-fine.evanescent_norm,
    quadrature_delta,tail_bounds,angular,windows:window_widths_nm.map(window),warnings:guide.warnings};
};
