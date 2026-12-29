'use strict';

const channel = require('./channel.cjs');
const positive = x => Number.isFinite(x) && x>0;
const pair = x => Array.isArray(x) && x.length===2 && x.every(Number.isFinite);
const array = (n,f) => Array.from({length:n},(_,i) => f(i));

// Crank-Nicolson diffraction along independent lines with zero exterior.
// A=I-i*r*D2. Solve A*v=u then replace u by 2*v-u.
// The Thomas pivots and modified upper diagonal are shared across lines.
function diffraction(n,lines,stride,shift,r) {
  const inv = [], upper = [];
  for (let j=0; j<n; ++j) {
    const [x,y] = j ? upper[j-1] : [0,0];
    const a = 1-r*y, b = 2*r+r*x, d = a*a+b*b;
    inv.push([a/d,-b/d]);
    upper.push([-r*b/d,-r*a/d]);
  }
  const vr = new Float64Array(n), vi = new Float64Array(n);
  return (re,im) => {
    for (let l=0; l<lines; ++l) {
      const start = l*shift;
      for (let j=0; j<n; ++j) {
        const i = start+j*stride;
        const a = re[i]-(j ? r*vi[j-1] : 0);
        const b = im[i]+(j ? r*vr[j-1] : 0);
        const [x,y] = inv[j];
        vr[j] = x*a-y*b;
        vi[j] = y*a+x*b;
      }
      for (let j=n-1; j>=0; --j) {
        const i = start+j*stride;
        if (j+1<n) {
          const [x,y] = upper[j];
          vr[j] -= x*vr[j+1]-y*vi[j+1];
          vi[j] -= y*vr[j+1]+x*vi[j+1];
        }
        re[i] = 2*vr[j]-re[i];
        im[i] = 2*vi[j]-im[i];
      }
    }
  };
}

module.exports = function bend(input) {
  const {wavelength_nm,n_clad,spacing_nm:h,max_step_nm,slices,refine=false,
    absorber_cells:rim=0,edge_attenuation_per_nm:alpha=0,incident,target} = input;
  const nx=slices?.[0]?.index_grid?.[0]?.length, ny=slices?.[0]?.index_grid?.length;
  const grid = (g,test) => Array.isArray(g) && g.length===ny &&
    g.every(row => Array.isArray(row) && row.length===nx && row.every(test));
  if (![wavelength_nm,n_clad,h,max_step_nm].every(positive) || typeof refine!=='boolean' ||
      !Number.isInteger(rim) || rim<0 || rim*2>=Math.min(nx,ny) ||
      !(rim===0 ? alpha===0 : positive(alpha))) throw new RangeError('invalid BPM scales or absorber');
  if (!(nx>=3 && ny>=3) || !Array.isArray(slices) || slices.length<2 ||
      !slices.every((s,i) => Number.isFinite(s?.z_nm) && (!i || slices[i-1].z_nm<s.z_nm) &&
        grid(s.index_grid,n => positive(n) && n>=n_clad && 1-(n_clad/n)**2<=0.1)))
    throw new RangeError('need increasing slices with common weak-guidance grids');
  const N=nx*ny, k=2*Math.PI/wavelength_nm, beta=k*n_clad;
  function endpoint(field,s) {
    if (field!==undefined) {
      if (!grid(field,pair)) throw new TypeError('expected complex endpoint grid');
      const data=field.flat();
      const norm=Math.sqrt(data.reduce((v,[a,b]) => v+a*a+b*b,0));
      if (!positive(norm)) throw new RangeError('unresolved endpoint norm');
      return {data:data.map(([a,b]) => [a/norm,b/norm]),mode:null};
    }
    const guide=channel({index_grid:s.index_grid,wavelength_nm,n_clad,spacing_nm:h,count:1});
    if (!guide.modes.length) throw new RangeError('unresolved fundamental, supply endpoint field');
    const {field_m_inv,...mode}=guide.modes[0];
    return {mode,data:field_m_inv.flat().map(v => [v*h*1e-9,0])};
  }
  const launch=endpoint(incident,slices[0]), receive=endpoint(target,slices.at(-1));
  const edge=array(N,i => Math.min(i%nx,nx-1-i%nx,Math.floor(i/nx),ny-1-Math.floor(i/nx)));
  const loss=edge.map(d => d<rim ? alpha*(1-d/rim)**2 : 0);
  const potential=slices.map(s => s.index_grid.flat().map(n => k*(n-n_clad)*(n+n_clad)/(2*n_clad)));
  const length=slices.at(-1).z_nm-slices[0].z_nm;
  const carrier=beta*length;
  if (!positive(carrier) || carrier*Number.EPSILON>1e-6) throw new RangeError('unresolved carrier phase');

  function propagate(multiplier) {
    const re=Float64Array.from(launch.data,v => v[0]), im=Float64Array.from(launch.data,v => v[1]);
    const cs=new Float64Array(N), sn=new Float64Array(N);
    let max_edge_fraction=0, max_rms_kh=0, max_potential_step_rad=0, max_r=0;
    let absorbed=0, steps=0;
    function sample() {
      let power=0, outer=0, gradient=0;
      for (let i=0;i<N;++i) {
        const p=re[i]**2+im[i]**2;
        power+=p;
        if (edge[i]===0) outer+=p;
        gradient+=i%nx ? (re[i]-re[i-1])**2+(im[i]-im[i-1])**2 : p;
        gradient+=i>=nx ? (re[i]-re[i-nx])**2+(im[i]-im[i-nx])**2 : p;
        if (i%nx===nx-1) gradient+=p;
        if (i>=N-nx) gradient+=p;
      }
      max_edge_fraction=Math.max(max_edge_fraction,outer);
      if (power>0) max_rms_kh=Math.max(max_rms_kh,Math.sqrt(gradient/power));
      return power;
    }
    function half() {
      for (let i=0;i<N;++i) {
        const a=re[i], b=im[i];
        re[i]=cs[i]*a-sn[i]*b;
        im[i]=sn[i]*a+cs[i]*b;
      }
    }
    const initial=sample();
    let output=initial;
    for (let l=1;l<slices.length;++l) {
      const span=slices[l].z_nm-slices[l-1].z_nm;
      const count=multiplier*Math.ceil(span/max_step_nm);
      if (!Number.isSafeInteger(count) || count<1) throw new RangeError('invalid step count');
      const dz=span/count, r=dz/(4*beta*h*h);
      if (!positive(r) || !positive(r*r)) throw new RangeError('unresolved diffraction scale');
      max_r=Math.max(max_r,r);
      const x=diffraction(nx,ny,1,nx,r), y=diffraction(ny,nx,nx,1,r);
      if (!Number.isFinite(dz*alpha)) throw new RangeError('unresolved absorber scale');
      const decay=loss.map(a => Math.exp(-a*dz/2));
      const lost=loss.map(a => -Math.expm1(-a*dz));
      function attenuate() {
        if (rim) for (let i=0;i<N;++i) absorbed+=lost[i]*(re[i]**2+im[i]**2);
        half();
      }
      for (let t=0;t<count;++t) {
        const f=(t+0.5)/count;
        for (let i=0;i<N;++i) {
          const phase=dz*((1-f)*potential[l-1][i]+f*potential[l][i]);
          if (!(phase*Number.EPSILON<1e-6)) throw new RangeError('unresolved propagation phase');
          max_potential_step_rad=Math.max(max_potential_step_rad,phase);
          cs[i]=decay[i]*Math.cos(phase/2);
          sn[i]=decay[i]*Math.sin(phase/2);
        }
        attenuate();
        x(re,im);
        y(re,im);
        attenuate();
        output=sample();
        ++steps;
      }
    }
    let a=0,b=0;
    const envelope=array(ny,j => array(nx,i => {
      const p=j*nx+i, [u,v]=receive.data[p];
      a+=u*re[p]+v*im[p];
      b+=u*im[p]-v*re[p];
      return [re[p],im[p]];
    }));
    if (![output,absorbed,a,b,max_rms_kh].every(Number.isFinite)) throw new RangeError('unresolved propagation');
    return {steps,envelope,output_fraction:output,absorbed_fraction:absorbed,
      energy_residual:output+absorbed-initial,overlap_amplitude:[a,b],overlap_fraction:a*a+b*b,
      diagnostics:{max_edge_fraction,max_rms_kh,max_rms_transverse_ratio:max_rms_kh/(beta*h),
        max_potential_step_rad,max_diffraction_r:max_r}};
  }
  const result=propagate(1);
  if (refine) {
    const fine=propagate(2);
    let error=0;
    fine.envelope.forEach((row,j) => row.forEach(([a,b],i) => {
      const [u,v]=result.envelope[j][i];
      error+=(a-u)**2+(b-v)**2;
    }));
    delete fine.envelope;
    result.refined={...fine,envelope_l2_delta:Math.sqrt(error),
      overlap_fraction_delta:fine.overlap_fraction-result.overlap_fraction};
  }
  return {method:'scalar-split-CN-BPM',wavelength_nm,n_clad,spacing_nm:h,carrier_phase_rad:carrier,
    input_mode:launch.mode,target_mode:receive.mode,absorber_cells:rim,edge_attenuation_per_nm:alpha,...result};
};
