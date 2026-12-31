'use strict';

// All grids are rows of y, with x varying fastest. The forward transform
// divides by the sample count so that each bin is a plane wave amplitude.
const tau = 2 * Math.PI;
const norm2 = ([a, b]) => a * a + b * b;
const product = ([a, b], [c, d]) => [a * c - b * d, a * d + b * c];
const grid = (h, w, fn) => Array.from({length: h}, (_, y) =>
  Array.from({length: w}, (_, x) => fn(y, x)));

// Precompute one axis plan and reuse it for all lines. Never pad to a
// different length, which would change the physical Fourier frequencies.
function axisPlan(n, inverse) {
  const roots = Array.from({length: n}, (_, k) => {
    const angle = (inverse ? tau : -tau) * k / n;
    return [Math.cos(angle), Math.sin(angle)];
  });
  const divisor = inverse ? 1 : n;
  if (n & (n - 1)) {
    return at => Array.from({length: n}, (_, k) => {
      let real = 0, imag = 0;
      for (let j = 0; j < n; j++) {
        const [r, i] = product(at(j), roots[(k * j) % n]);
        real += r;
        imag += i;
      }
      return [real / divisor, imag / divisor];
    });
  }

  // Radix-2 decimation in time. Copy each input line in bit-reversed
  // order, then form butterflies in private scratch space.
  const order = new Uint32Array(n);
  for (let i = 1; i < n; i++) {
    order[i] = (order[i >> 1] >> 1) + (i & 1) * (n >> 1);
  }
  const re = new Float64Array(n), im = new Float64Array(n);
  return at => {
    for (let i = 0; i < n; i++) {
      const z = at(order[i]);
      re[i] = z[0];
      im[i] = z[1];
    }
    for (let span = 2; span <= n; span *= 2) {
      const half = span / 2, stride = n / span;
      for (let start = 0; start < n; start += span) {
        for (let k = 0; k < half; k++) {
          const a = start + k, b = a + half;
          const root = roots[k * stride];
          const real = re[b] * root[0] - im[b] * root[1];
          const imag = im[b] * root[0] + re[b] * root[1];
          re[b] = re[a] - real;
          im[b] = im[a] - imag;
          re[a] += real;
          im[a] += imag;
        }
      }
    }
    return Array.from({length: n}, (_, i) => [re[i] / divisor, im[i] / divisor]);
  };
}

function transform(field, inverse = false) {
  const h = field.length, w = field[0].length;
  const across = axisPlan(w, inverse);
  const down = h === w ? across : axisPlan(h, inverse);
  const rows = field.map(row => across(i => row[i]));
  const columns = Array.from({length: w}, (_, x) => down(j => rows[j][x]));
  return grid(h, w, (y, x) => columns[x][y]);
}

function checkGrid(field, h, w) {
  if (!Array.isArray(field) || field.length !== h) throw Error('invalid grid height');
  for (const row of field) {
    if (!Array.isArray(row) || row.length !== w) throw Error('invalid grid width');
    for (const p of row) {
      if (!Array.isArray(p) || p.length !== 2 ||
          !Number.isFinite(p[0]) || !Number.isFinite(p[1])) {
        throw Error('samples must be finite [real, imaginary] pairs');
      }
    }
  }
}

function direction(j, count, step, lambda) {
  const order = 2 * j < count ? j : j - count;
  // For even grids choose the negative order at Nyquist.
  return order / count * (lambda / step);
}

// Mean of exp(i (kx_i-kx_j) x) over an interval. Keep signed order
// differences, which can exceed the Nyquist order of the sampled field.
function interval(n, pitch, center, size, side = 0) {
  const period = n * pitch;
  if (!Number.isFinite(period) || !(size > 0 && size <= period) || !Number.isFinite(center)) {
    throw Error('rectangle must have finite center and positive size within one period');
  }
  const order = j => 2*j < n ? j : j-n;
  return grid(n,n,(j,i) => {
    const delta = order(i)-order(j);
    if (!delta) return [1,0];
    if (!side && size === period) return [0,0];
    const a = Math.PI * delta * (size/period);
    const b = tau * delta * ((center%period)/period) + side*a;
    const sinc = !side && a ? Math.sin(a)/a : 1;
    return [sinc*Math.cos(b),sinc*Math.sin(b)];
  });
}

const plus = ([a,b],[c,d]) => [a+c,b+d];
const minus = ([a,b],[c,d]) => [a-c,b-d];
const times = ([a,b],s) => [a*s,b*s];
const correlation = (e,[a,b]) => product(e,[a,-b]);

// Apply the separable window to one electric component before pairing
// with the conjugated magnetic spectrum. No sampled intensity products.
function average(E,H,X,Y) {
  const h = E.length, w = E[0].length;
  const across = grid(h,w,(y,x) =>
    X[x].reduce((s,v,i) => plus(s,product(v,E[y][i])),[0,0]));
  let total = [0,0];
  for (let y=0;y<h;y++) for (let x=0;x<w;x++) {
    const value = Y[y].reduce((s,v,j) => plus(s,product(v,across[j][x])),[0,0]);
    total = plus(total,correlation(value,H[y][x]));
  }
  return total;
}

// Mean of exp((-a + i b) z) from z=0 to 1 and its endpoint.
// expm1 and the half-angle identity avoid loss for short boxes.
function axial(a,b) {
  const decay = Math.exp(-a);
  const end = [decay*Math.cos(b),decay*Math.sin(b)];
  const scale = Math.hypot(a,b);
  if (!scale) return [[1,0],end];
  const re = Math.expm1(-a)-2*decay*Math.sin(b/2)**2;
  return [product([re/scale,end[1]/scale],[-a/scale,-b/scale]),end];
}

// Integrate each E_i x H_j* and the two energy densities independently.
// The coefficients are already propagated to the lower z face.
function boxFlux(depth,rect,X,Y,E,H,unit,lambda,n,dx,dy,carrier) {
  const h = E[0].length, w = E[0][0].length;
  const [sx,sy] = rect.size;
  const walls = (count,pitch,i) => [-1,1].map(side =>
    interval(count,pitch,rect.center[i],rect.size[i],side));
  const sides = [walls(w,dx,0),walls(h,dy,1)];
  const bins = grid(h,w,(y,x) => {
    const u = direction(x,w,dx,lambda)+carrier[0], v = direction(y,h,dy,lambda)+carrier[1];
    const q = 1-u*u-v*v;
    const t = Math.abs(q)<1e-14 ? 0 : Math.sqrt(Math.abs(q));
    return {x,y,prop:q>0?t:0,decay:q<0?t:0,
      e:E.map(z=>times(z[y][x],unit)),h:H.map(z=>z[y][x])};
  }).flat();
  const length = tau*depth/lambda;
  const face = Array.from({length:6},()=>[0,0]);
  let electric = 0, magnetic = 0;
  for (const i of bins) for (const j of bins) {
    const x = X[j.x][i.x], y = Y[j.y][i.y], xy = product(x,y);
    const [z,end] = axial(length*(i.decay+j.decay),length*(i.prop-j.prop));
    const volume = product(xy,z);
    for (let k=0;k<3;k++) {
      const a = (k+1)%3, b = (k+2)%3;
      const p = minus(correlation(i.e[a],j.h[b]),correlation(i.e[b],j.h[a]));
      electric += product(volume,correlation(i.e[k],j.e[k]))[0];
      magnetic += product(volume,correlation(i.h[k],j.h[k]))[0];
      const weighted = product(p,k===2 ? xy : product(k===0?y:x,z));
      if (k===2) {
        face[4] = minus(face[4],weighted);
        face[5] = plus(face[5],product(weighted,end));
      } else {
        const m = k===0 ? j.x : j.y, l = k===0 ? i.x : i.y;
        face[2*k] = minus(face[2*k],product(weighted,sides[k][0][m][l]));
        face[2*k+1] = plus(face[2*k+1],product(weighted,sides[k][1][m][l]));
      }
    }
  }
  const areas = [sy*depth,sx*depth,sx*sy];
  const outward = face.map((z,i)=>times(z,areas[i>>1]*.5e-18));
  const net_w = outward.reduce(plus,[0,0]);
  const c0 = 299792458, Z0 = 376.730313;
  const volume_m3 = sx*sy*depth*1e-27;
  const electric_j = electric*n*n*volume_m3/(4*c0*Z0);
  const magnetic_j = magnetic*Z0*volume_m3/(4*c0);
  const omega = tau*c0*1e9/(lambda*n);
  const reactive_w = 2*omega*(magnetic_j-electric_j);
  const closure_w = minus(net_w,[0,reactive_w]);
  if (![...outward.flat(),electric_j,magnetic_j,...closure_w].every(Number.isFinite)) {
    throw Error('box flux overflow');
  }
  const [xmin,xmax,ymin,ymax,zmin,zmax] = outward;
  return {outward_w:{xmin,xmax,ymin,ymax,zmin,zmax},net_w,
    electric_j,magnetic_j,reactive_w,closure_w};
}

// A common order shift cancels between E and H*. Place the contiguous
// signed band in slots 0..n-1, padding to resolve every difference order.
function pixels(spec,a,b,hx,hy,unit,dx,dy) {
  const {shape,center_nm,pitch_nm,active_nm=pitch_nm}=spec??{};
  const positive=x=>Number.isFinite(x)&&x>0;
  const pair=(v,f)=>Array.isArray(v)&&v.length===2&&v.every(f);
  if (!pair(shape,v=>Number.isInteger(v)&&v>=1&&v<=256) ||
      !pair(center_nm,Number.isFinite)||!pair(pitch_nm,positive)||!pair(active_nm,positive)||
      active_nm.some((v,i)=>v>pitch_nm[i])||
      Object.keys(spec).some(k=>!['shape','center_nm','pitch_nm','active_nm'].includes(k)))
    throw Error('invalid vector detector geometry');
  const h=a.length,w=a[0].length;
  const padded=n=>2**Math.ceil(Math.log2(2*n-1));
  const H=padded(h),W=padded(w);
  function expand(g) {
    return transform(grid(H,W,(y,x)=>y<h&&x<w?
      g[(y+Math.ceil(h/2))%h][(x+Math.ceil(w/2))%w]:[0,0]),true);
  }
  function cross(e,m) {
    const E=expand(e),M=expand(m);
    return grid(H,W,(y,x)=>correlation(E[y][x],M[y][x]));
  }
  const p=cross(a,hy),q=cross(b,hx);
  const coefficients=transform(grid(H,W,(y,x)=>times(minus(p[y][x],q[y][x]),unit/2)));
  // The origin is the first field sample. Clip to the surrounding
  // sample cells instead of integrating periodic copies outside them.
  function windows(axis,n,d,N) {
    const count=shape[1-axis],pitch=pitch_nm[axis],size=active_nm[axis],period=n*d;
    return Array.from({length:count},(_,i)=>{
      const c=center_nm[axis]+(i-(count-1)/2)*pitch;
      const lo=Math.max(-d/2,c-size/2),hi=Math.min(period-d/2,c+size/2);
      if (!Number.isFinite(c)||!(c+size/2>c-size/2)) throw Error('unresolved pixel');
      const length=Math.max(0,hi-lo);
      const coverage=length/size;
      if (!Number.isFinite(coverage)||coverage>1+1e-10) throw Error('unresolved coverage');
      const weights=Array.from({length:N},(_,k)=>{
        if (!length) return [0,0];
        const order=2*k<N?k:k-N;
        const arg=Math.PI*order*length/period;
        const phase=Math.PI*order*(hi+lo)/period;
        const v=length*1e-9*(arg?Math.sin(arg)/arg:1);
        return [v*Math.cos(phase),v*Math.sin(phase)];
      });
      return {coverage,weights};
    });
  }
  const X=windows(0,w,dx,W),Y=windows(1,h,dy,H);
  const dot=(weights,at)=>weights.reduce((s,v,k)=>plus(s,product(v,at(k))),[0,0]);
  const rows=coefficients.map(row=>X.map(x=>dot(x.weights,k=>row[k])));
  const pixel_coverage=Y.map(y=>X.map(x=>y.coverage*x.coverage));
  const pixel_covered_flux_W=Y.map(y=>X.map((_,i)=>dot(y.weights,k=>rows[k][i])));
  const pixel_W=pixel_covered_flux_W.map((row,j)=>row.map((z,i)=>
    Math.abs(pixel_coverage[j][i]-1)<=1e-12?z[0]:null));
  const covered_flux_W=pixel_covered_flux_W.flat().reduce(plus,[0,0]);
  const full=!pixel_W.some(row=>row.includes(null));
  return {shape,center_nm,pitch_nm,active_nm,status:full?'covered':'partial',
    pixel_coverage,pixel_covered_flux_W,pixel_W,covered_flux_W,active_W:full?covered_flux_W[0]:null};
}

function vectorFlux(options, spectra, result, lambda, n, dx, dy, flux, raw, carrier) {
  const {field_unit_v_m:unit, rectangle_nm:rect, box_depth_nm:depth} = options ?? {};
  if (!(Number.isFinite(unit) && unit>0)) throw Error('positive field_unit_v_m required');
  const [a,b,c] = spectra, h = a.length, w = a[0].length;
  if (depth !== undefined && (!rect || !(Number.isFinite(depth) && depth>0) || w*h>256)) {
    throw Error('box requires rectangle_nm, positive box_depth_nm and at most 256 samples');
  }
  const admittance = n / 376.730313;
  const magnetic = [0,1,2].map(() => grid(h,w,() => [0,0]));
  for (let y=0;y<h;y++) for (let x=0;x<w;x++) {
    const u = direction(x,w,dx,lambda)+carrier[0], v = direction(y,h,dy,lambda)+carrier[1];
    const q = 1-u*u-v*v;
    const s = Math.abs(q)<1e-14 ? 0 : Math.sqrt(Math.abs(q));
    const kz = q<0 ? [0,s] : [s,0];
    const ex = a[y][x], ey = b[y][x], ez = c[y][x];
    // H = (n/Z0) khat x E, including complex kz for evanescent bins.
    magnetic[0][y][x] = times(minus(times(ez,v),product(kz,ey)),unit*admittance);
    magnetic[1][y][x] = times(minus(product(kz,ex),times(ez,u)),unit*admittance);
    magnetic[2][y][x] = times(minus(times(ey,u),times(ex,v)),unit*admittance);
  }
  if(raw){
    raw.bins=grid(h,w,(y,x)=>{
      const u=direction(x,w,dx,lambda)+carrier[0],v=direction(y,h,dy,lambda)+carrier[1]
      const q=1-u*u-v*v
      const k=Math.abs(q)<1e-14?0:tau*Math.sqrt(Math.abs(q))/lambda
      return {E:spectra.map(g=>times(g[y][x],unit)),H:magnetic.map(g=>g[y][x]),
        beta:q>=0?k:0,decay:q<0?k:0}
    }).flat()
    raw.n=n
  }
  const E = [result.ex,result.ey,result.ez], H = magnetic.map(z => transform(z,true));
  for (const values of H) checkGrid(values,h,w);
  const h_a_m = grid(h,w,(y,x) => H.map(component => component[y][x]));
  let sum = [0,0];
  const complex_flux_w_m2 = grid(h,w,(y,x) => [0,1,2].map(l => {
    const j = (l+1)%3, k = (l+2)%3;
    const term = (a,b) => correlation(E[a][y][x],H[b][y][x]);
    const z = times(minus(term(j,k),term(k,j)),unit/2);
    if (!z.every(Number.isFinite)) throw Error('flux overflow');
    if (l===2) sum = plus(sum,z);
    return z;
  }));
  const area = dx*dy*1e-18;
  const cell_flux_w = times(sum,area);
  const forward_w = unit*unit*admittance*flux*area*w*h/2;
  const closure_w = cell_flux_w[0]-forward_w;
  const out = {h_a_m,complex_flux_w_m2,cell_flux_w,forward_w,closure_w};
  if (options.detector!==undefined)
    out.detector=pixels(options.detector,a,b,magnetic[0],magnetic[1],unit,dx,dy);
  if (rect !== undefined) {
    const {center,size} = rect ?? {};
    if (![center,size].every(v=>Array.isArray(v)&&v.length===2&&v.every(Number.isFinite))) {
      throw Error('rectangle_nm needs center and size pairs');
    }
    const X = interval(w,dx,center[0],size[0]);
    const Y = interval(h,dy,center[1],size[1]);
    if (depth !== undefined) out.box = boxFlux(depth,rect,X,Y,spectra,magnetic,unit,lambda,n,dx,dy,carrier);
    out.rectangle_flux_w = times(minus(average(a,magnetic[1],X,Y),average(b,magnetic[0],X,Y)),
      unit*size[0]*size[1]*1e-18/2);
  }
  if (![...cell_flux_w,forward_w,closure_w,...(out.rectangle_flux_w??[])].every(Number.isFinite)) {
    throw Error('integrated flux overflow');
  }
  return out;
}

// In a transparent interval use the same analytic model for phase
// propagation and for d(omega epsilon)/d omega. Require the passive
// undamped oscillator subset, with any poles outside the validity band.
function transparentHost(spec, wavelength_nm) {
  if (spec?.model !== 'sellmeier') return null;
  const sample = require('./materials.cjs').analytic(spec,wavelength_nm);
  const [phase_index,loss] = sample.index;
  if (loss!==0 || !spec.terms.every(([B,C])=>B>=0 && C>=0)
      || !Number.isFinite(sample.group_index) || sample.group_index<phase_index) {
    throw Error('transparent host needs nonnegative Sellmeier terms and finite group index');
  }
  return {model:spec.model,source:spec.source,valid_nm:spec.valid_nm.slice(),
    wavelength_nm,phase_index,group_index:sample.group_index,dn_per_nm:sample.dn_per_nm};
}

function storedEnergy(box,host) {
  // Electric and magnetic terms in the monochromatic Poynting identity
  // must remain at the phase index. Add the slope correction separately.
  const correction_j = -2*host.wavelength_nm*host.dn_per_nm/host.phase_index*box.electric_j;
  const electric_j = box.electric_j+correction_j;
  const total_j = electric_j+box.magnetic_j;
  if (!Number.isFinite(total_j) || box.electric_j<0 || box.magnetic_j<0) {
    throw Error('unresolved dispersive energy integral');
  }
  return {electric_j,magnetic_j:box.magnetic_j,correction_j,total_j};
}

function waves(input,raw) {
  const {wavelength_nm, n:spec = 1, dx_nm, dy_nm, z_nm, field, ex, ey} = input;
  const host = transparentHost(spec,wavelength_nm);
  const n = host ? host.phase_index : spec;
  if (![wavelength_nm, n, dx_nm, dy_nm].every(v => Number.isFinite(v) && v > 0)
      || !Number.isFinite(z_nm) || z_nm < 0) {
    throw Error('positive wavelength, index, pitches and nonnegative distance required');
  }
  const vector = field === undefined;
  if (!vector && (ex !== undefined || ey !== undefined)) throw Error('ambiguous field');
  const first = vector ? ex : field;
  const h = first?.length, w = first?.[0]?.length;
  if (!(h >= 1 && w >= 1 && h <= 128 && w <= 128)) throw Error('grid axes require 1..128 samples');
  checkGrid(first, h, w);
  if (vector) checkGrid(ey, h, w);

  // Periodic envelopes measured relative to exp(i k (u0 x + v0 y)).
  // A shared carrier drops out of E x H* and all difference orders.
  const {carrier_uv:carrier=[0,0]} = input;
  if (!Array.isArray(carrier) || carrier.length!==2 || !carrier.every(Number.isFinite)
      || !(Math.hypot(...carrier)<1)) throw Error('expected a propagating carrier_uv pair');
  const lambda = wavelength_nm / n;
  const distance = tau * z_nm / lambda;
  if (!(lambda > 0) || ![lambda, distance, lambda / dx_nm, lambda / dy_nm].every(Number.isFinite)) {
    throw Error('invalid optical scales');
  }
  const a = transform(first);
  const b = vector ? transform(ey) : null;
  const c = vector ? grid(h, w, () => [0, 0]) : null;
  let inputNorm = 0, outputNorm = 0, evanescent = 0, nyquist = 0, flux = 0;
  let grazingResidual = 0;
  for (let y = 0; y < h; y++) {
    const v = direction(y, h, dy_nm, lambda)+carrier[1];
    for (let x = 0; x < w; x++) {
      const u = direction(x, w, dx_nm, lambda)+carrier[0];
      const q = 1 - u * u - v * v;
      if (!Number.isFinite(q)) throw Error('frequency overflow');
      const grazing = Math.abs(q) < 1e-14;
      const s = grazing ? 0 : Math.sqrt(Math.abs(q));
      const phase = q < 0 ? [Math.exp(-distance * s), 0] :
        [Math.cos(distance * s), Math.sin(distance * s)];
      const amplitude = norm2(a[y][x]) + (vector ? norm2(b[y][x]) : 0);
      inputNorm += amplitude;
      outputNorm += amplitude * norm2(phase);
      if (q < 0 && !grazing) evanescent += amplitude;
      if (2 * x === w || 2 * y === h) nyquist += amplitude;
      let longitudinal = 0;
      if (vector) {
        // k.E = 0, with kz/k = s or i*s. At grazing incidence the
        // tangential field alone cannot fix Ez. Resolve with Ez = 0.
        const dot = a[y][x].map((e, i) => u * e + v * b[y][x][i]);
        if (grazing) {
          grazingResidual += norm2(dot);
        } else {
          const ez = product(dot, q < 0 ? [0, 1 / s] : [-1 / s, 0]);
          longitudinal = norm2(ez);
          c[y][x] = product(ez, phase);
        }
        b[y][x] = product(b[y][x], phase);
      }
      if (q > 0) flux += s * (amplitude + longitudinal);
      a[y][x] = product(a[y][x], phase);
    }
  }
  if (![inputNorm, outputNorm, flux].every(Number.isFinite)) throw Error('field overflow');
  if (grazingResidual > 1e-24 * inputNorm) throw Error('incompatible grazing vector bin');
  const diagnostics = {
    ...(host ? {host} : {}),
    ...(input.carrier_uv===undefined ? {} : {carrier_uv:carrier}),
    input_transverse_mean_square: inputNorm,
    output_transverse_mean_square: outputNorm,
    evanescent_fraction: inputNorm ? evanescent / inputNorm : null,
    nyquist_fraction: inputNorm ? nyquist / inputNorm : null,
    normalized_forward_flux: flux,
    undersampled_propagating_disk: dx_nm > lambda/(2*(1+Math.abs(carrier[0]))) ||
      dy_nm > lambda/(2*(1+Math.abs(carrier[1])))
  };
  const result = vector ? {ex: transform(a, true), ey: transform(b, true), ez: transform(c, true)}
    : {field: transform(a, true)};
  for (const values of Object.values(result)) checkGrid(values, h, w);
  if (input.vector_flux !== undefined) {
    if (!vector) throw Error('vector_flux requires ex and ey');
    result.vector_flux = vectorFlux(input.vector_flux,[a,b,c],result,lambda,n,dx_nm,dy_nm,flux,raw,carrier);
    const box = result.vector_flux.box;
    if (box && host) box.stored = storedEnergy(box,host);
  }
  return {...result, diagnostics};
};

module.exports=input=>waves(input)
module.exports.bins=input=>{
  const raw={}
  raw.diagnostics=waves(input,raw).diagnostics
  return raw
}
module.exports.axial=axial
module.exports.interval=interval
module.exports.transparentHost=transparentHost
