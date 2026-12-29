'use strict';
const fiber = require('../os_photonics/fiber.cjs');
function check(v) { if (!v) throw Error('fiber check failed'); }
function near(x,y,tol) { if (!(Math.abs(x-y)<=tol)) throw Error(x+' vs '+y); }
const e = {wavelength_nm:1550,n_core:1.45,n_clad:1.444,radius_nm:4100,
  waist_nm:5000,radii_nm:[0,4100,8200]};
const example = fiber(e);
const atV = V => fiber({...e,wavelength_nm:e.wavelength_nm*example.V/V});
const p = atV(2);
check(p.status==='solved' && p.single_mode && p.n_eff>e.n_clad && p.n_eff<e.n_core);
near(p.u**2+p.w**2,4,1e-14);
near(p.u,1.5281840299453824,2e-13);

// Independent core angular average, cladding harmonic-number series
// K0 = sum ((x/2)^k/k!)² (H_k - gamma - log(x/2)), K1 = -K0'.
function angular(x) {
  let j0 = 0, j1 = 0;
  for (let i=0;i<32;++i) {
    const c = Math.cos(Math.PI*(i+0.5)/32);
    j0 += Math.cos(x*c)/32;
    j1 += c*Math.sin(x*c)/32;
  }
  return [j0,j1];
}
function harmonic(x) {
  let k0=0, k1=0, t=1, h=-0.5772156649015329-Math.log(x/2);
  for (let k=0;k<30;++k) {
    k0 += t*h;
    k1 += t*(1-2*k*h)/x;
    h += 1/(k+1);
    t *= (x/(2*k+2))**2;
  }
  return [k0,k1];
}
const [j0,j1] = angular(p.u), [k0,k1] = harmonic(p.w);
near(p.u*j1*k0,p.w*k1*j0,1e-14);
near(p.field_sqrtW_per_nm[1]/p.field_sqrtW_per_nm[0],j0,1e-14);
near(p.field_sqrtW_per_nm[2]/p.field_sqrtW_per_nm[1],harmonic(2*p.w)[0]/k0,1e-13);

// Uniform midpoint rule in r/a. For the long tail transform cosh(t)=1+s².
function exterior(x) {
  let sum=0;
  for (let i=0;i<80;++i) {
    const s = (i+0.5)/10;
    sum += Math.exp(-x*(1+s*s))*0.2/Math.sqrt(2+s*s);
  }
  return sum;
}
let power=0, fourth=0, overlap=0;
const scale = e.radius_nm*p.field_sqrtW_per_nm[0], g=e.waist_nm/e.radius_nm;
for (let i=0;i<28000;++i) {
  const r=(i+0.5)/2000;
  const f=scale*(r<1 ? angular(p.u*r)[0] : j0*exterior(p.w*r)/k0);
  const area=2*Math.PI*r/2000;
  power += area*f*f;
  fourth += area*f**4;
  overlap += area*f*Math.sqrt(2/Math.PI)/g*Math.exp(-(r*r)/(g*g));
}
near(power,1,5e-8);
near(p.effective_area_um2*fourth,(e.radius_nm/1000)**2,2e-6);
near(p.gaussian_power_fraction,overlap**2,1e-7);
check(Math.abs(p.diagnostics.power_residual)<1e-9 && p.diagnostics.tail_power_fraction<1e-20);

const small=atV(0.46), high=atV(24);
check(small.w>0 && small.b<1e-6 && small.effective_area_um2>1e6);
near(small.w,2*Math.exp(-0.5772156649015329+0.25-2/small.V**2),0.003*small.w);
check(high.u>2.3 && high.u<high.LP11_cutoff_V && high.core_power_fraction>0.999);
check(atV(2.4048).single_mode && !atV(2.4049).single_mode);
check(atV(0.3).status==='unresolved' && atV(26).status==='unresolved');
const doubled=fiber({...e,wavelength_nm:3100,radius_nm:8200,waist_nm:10000});
near(doubled.effective_area_um2,4*example.effective_area_um2,1e-10);
near(doubled.gaussian_power_fraction,example.gaussian_power_fraction,1e-13);
for (const invalid of [{n_core:1.9},{n_core:e.n_clad},{waist_nm:0},{radii_nm:[-1]},{panels:75}]) {
  let failed=false;
  try {fiber({...e,...invalid});} catch (error) {failed=error instanceof RangeError;}
  check(failed);
}
