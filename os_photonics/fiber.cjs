'use strict';

// Scalar LP01. Core J0,J1 by regular power series, 0 <= x <= j01.
const j01 = 2.404825557695773;
function J(x,terms) {
  let a = 1, b = x/2;
  let j0 = a, j1 = b;
  for (let k=1; k<terms; ++k) {
    a *= -x*x/(4*k*k);
    b *= -x*x/(4*k*(k+1));
    j0 += a;
    j1 += b;
  }
  return [j0,j1];
}

// K_n(x) = integral exp(-x cosh(t)) cosh(nt) dt on [0,infinity).
function K(x,n) {
  const h = Math.acosh(1+50/x)/n;
  let k0 = 0, k1 = 0;
  for (let i=0; i<=n; ++i) {
    const c = Math.cosh(i*h);
    const term = Math.exp(-x*c)*(i===0 || i===n ? 0.5 : 1);
    k0 += term;
    k1 += term*c;
  }
  return [h*k0,h*k1];
}

const positive = x => Number.isFinite(x) && x>0;
const pi = Math.PI;
module.exports = function fiber(input) {
  const {n_core:n,n_clad:m,wavelength_nm:lambda,radius_nm:a,waist_nm:g,
    radii_nm=[],panels=512} = input;
  if (![n,m,lambda,a,g].every(positive) || n<=m ||
      !Array.isArray(radii_nm) || !radii_nm.every(r => Number.isFinite(r) && r>=0) ||
      !Number.isInteger(panels) || panels<64 || panels>4096 || panels%4!==0) {
    throw new RangeError('need positive indices n_core > n_clad, wavelength, radius, waist, nonnegative radii and panels divisible by 4 in [64,4096]');
  }
  const delta = (n-m)*(n+m)/(2*n*n);
  const V = (2*pi*a/lambda)*Math.sqrt((n-m)*(n+m));
  if (!(delta<=0.02) || !(g/a>=0.2 && g/a<=20) ||
      !positive(a*a) || !positive(1/(a*a))) {
    throw new RangeError('unsupported weak guidance or scale: require Delta <= 0.02 and waist/radius in [0.2,20]');
  }
  if (!positive(V)) throw new RangeError('unresolved V');
  const info = {method:'scalar-step-index-LP01',wavelength_nm:lambda,radius_nm:a,
    waist_nm:g,n_core:n,n_clad:m,delta,V,single_mode:V<j01,LP11_cutoff_V:j01};
  if (V<0.45 || V>25) return {...info,status:'unresolved',reason:'solver V range [0.45,25], LP01 has no positive cutoff'};

  // Bisect log(w/u) to retain precision in the weakly confined limit.
  function solve(order,terms) {
    function at(t) {
      const ratio = Math.exp(t);
      const u = V/Math.hypot(1,ratio), w = ratio*u;
      const [j0,j1] = J(u,terms), [k0,k1] = K(w,order);
      const residual = u*j1/j0-w*k1/k0;
      return {u,w,j0,j1,k0,k1,residual};
    }
    let lo = -16, hi = 5;
    for (let i=0;i<65;++i) {
      const mid = (lo+hi)/2;
      if (V/Math.hypot(1,Math.exp(mid))>=j01 || at(mid).residual>0) lo=mid;
      else hi=mid;
    }
    return at((lo+hi)/2);
  }
  const root = solve(160,20), coarse = solve(80,12);
  const {u,w,j0,j1,k0,k1,residual} = root;
  if (!(Math.abs(residual)<1e-9)) return {...info,status:'unresolved',reason:'interface residual',residual};
  const b = (w/V)**2;
  const index_gap = b*(n-m)*(n+m)/(Math.sqrt(m*m+b*(n-m)*(n+m))+m);
  const core = pi*(j0*j0+j1*j1);
  const clad = pi*j0*j0*((k1/k0)**2-1);
  const norm = core+clad;
  const field = r => r<=1 ? J(u*r,20)[0] : w*r>800 ? 0 : j0*K(w*r,160)[0]/k0;
  const gaussian = r => Math.sqrt(2/pi)/(g/a)*Math.exp(-((r/(g/a))**2));
  // Integrate across the core and logarithmically across the cladding.
  const span = Math.log1p(26/w);
  function integrate(N) {
    let power = 0, fourth = 0, overlap = 0;
    for (let i=0;i<=N;++i) {
      const t = i/N;
      const weight = (i===0 || i===N ? 1 : i%2 ? 4 : 2)*2*pi/(3*N);
      function add(r,jacobian) {
        const f = field(r)/Math.sqrt(norm), measure = weight*r*jacobian;
        power += measure*f*f;
        fourth += measure*f**4;
        overlap += measure*f*gaussian(r);
      }
      add(t,1);
      const r = Math.exp(t*span);
      add(r,r*span);
    }
    return {power,area:(a/1000)**2/fourth,overlap};
  }
  const fine = integrate(panels), half = integrate(panels/2);
  const end = w+26;
  const [e0,e1] = K(end,160);
  const tail = pi*(j0/k0)**2*(end/w)**2*(e1*e1-e0*e0)/norm;
  if (![fine.area,half.area].every(positive)) throw new RangeError('unresolved area scale');
  return {...info,status:'solved',u,w,b,n_eff:m+index_gap,n_eff_minus_clad:index_gap,
    beta_rad_per_nm:2*pi*(m+index_gap)/lambda,
    core_power_fraction:core/norm,effective_area_um2:fine.area,
    gaussian_amplitude:[fine.overlap,0],gaussian_power_fraction:fine.overlap**2,
    radii_nm,field_sqrtW_per_nm:radii_nm.map(r => field(r/a)/(a*Math.sqrt(norm))),
    diagnostics:{interface_log_slope_residual:residual,
      special_function_refinement:{u_delta:u-coarse.u,w_relative_delta:(w-coarse.w)/w,
        j0_delta:j0-J(u,12)[0],j1_delta:j1-J(u,12)[1],
        k0_relative_delta:1-K(w,80)[0]/k0,k1_relative_delta:1-K(w,80)[1]/k1},
      panels,tail_power_fraction:tail,power_residual:fine.power+tail-1,
      area_delta_um2:fine.area-half.area,overlap_delta:fine.overlap-half.overlap}};
};
