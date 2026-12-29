'use strict';
const fiberhe=require('./fiberhe.cjs');
const fiberhigher=require('./fiberhigher.cjs');
const tau=2*Math.PI;
const positive=x=>Number.isFinite(x)&&x>0;
const pair=z=>Array.isArray(z)&&z.length===2&&z.every(Number.isFinite);
const sinc=x=>x===0?1:Math.sin(x)/x;
const dot=(x,y)=>x[0]*y[0]+x[1]*y[1];
const power=v=>v.reduce((p,z)=>p+dot(z,z),0);

// Transverse Cartesian fields contain orders up to two. Integrate the
// product (orders 0..4) by its finite Fourier series on a centered sector.
function grid(a,{radius_nm:R,center_rad:c,span_rad:s},N) {
  const points_nm=[],weights=[];
  const angles=Array.from({length:12},(_,i)=>{
    const phi=tau*i/12;
    let sum=1;
    for (let l=1;l<=4;l++) sum+=2*Math.cos(l*phi)*sinc(l*s/2);
    return [Math.cos(c+phi),Math.sin(c+phi),s*sum/12];
  });
  // Four-point Gauss panels. Split at the dielectric jump and use
  // log radius outside, avoiding samples exactly on the interface.
  for (const outer of R>a?[false,true]:[false]) {
    const h=(outer?Math.log(R/a):Math.min(R,a))/N;
    for (let i=0;i<N;i++) for (const [x,w] of [
      [0.8611363115940526,0.34785484513745385],[0.3399810435848563,0.6521451548625461]
    ]) for (const sign of [-1,1]) {
      const t=h*(i+(1+sign*x)/2),r=outer?a*Math.exp(t):t;
      const area=r*(outer?r:1)*h*w*0.5e-18;
      for (const [u,v,d] of angles) {
        points_nm.push([r*u,r*v]);
        weights.push(area*d);
      }
    }
  }
  return {points_nm,weights};
}

function receiver(spec,sector,panels) {
  const {points_nm,weights}=grid(spec.radius_nm,sector,panels);
  const h=fiberhigher({...spec,points_nm});
  const modes=[0,Math.PI/2].map(polarization_rad=>fiberhe({...spec,points_nm,polarization_rad}));
  modes.push(...h.modes);
  const gram=modes.map(x=>modes.map(y=>{
    let g=0;
    for (let i=0;i<weights.length;i++) {
      const e=x.fields[i].E_V_m,b=y.fields[i].H_A_m;
      g+=weights[i]*(e[0][0]*b[1][0]-e[1][0]*b[0][0])/2;
    }
    return g;
  }));
  if (!gram.flat().every(Number.isFinite)) throw new RangeError('unresolved aperture');
  return {gram,beta:modes.map(m=>m.beta_rad_per_nm),names:['HE11_x','HE11_y',...h.modes.map(m=>m.name)],
    V:h.V,status:h.status,single_mode:h.single_mode};
}

function observe(gram,v,factors) {
  let sector_net_W=0,mean_sector_net_W=0;
  for (let i=0;i<v.length;i++) for (let j=0;j<v.length;j++) {
    const term=gram[i][j]*dot(v[i],v[j]);
    sector_net_W+=term;
    mean_sector_net_W+=factors[i][j]*term;
  }
  const project=sign=>gram.map((row,j)=>[0,1].map(k=>
    v.reduce((s,z,i)=>s+z[k]*(gram[i][j]+sign*row[i])/2,0)));
  const forward=project(1),backward=project(-1);
  if (![sector_net_W,mean_sector_net_W,power(forward),power(backward)].every(Number.isFinite))
    throw new RangeError('nonfinite sector projection');
  return {sector_net_W,mean_sector_net_W,window_forward:forward,window_backward:backward};
}

module.exports=function fiberbeat(input) {
  const {sector,lengths_nm,half_range_nm:d=0,panels=12,port}=input;
  if (!positive(sector?.radius_nm)||!Number.isFinite(sector.center_rad)||Math.abs(sector.center_rad)>1e6||
      !positive(sector.span_rad)||sector.span_rad>tau||!Number.isFinite(d)||d<0||
      !Array.isArray(lengths_nm)||!lengths_nm.length||lengths_nm.length>1024||
      !lengths_nm.every(x=>Number.isFinite(x)&&x>=d)||
      !Number.isInteger(panels)||panels<4||panels>128||panels%2)
    throw new RangeError('need a circular sector, nonnegative lengths covering the half range and even panels 4..128');
  if (input.backward!==undefined) throw new RangeError('only forward propagation is supported');
  const imported=port!==undefined;
  if (imported&&(port?.method!=='weighted-fiber-trace'||
      ['forward','source','n_core','n_clad','wavelength_nm','radius_nm'].some(k=>input[k]!==undefined)))
    throw new RangeError('supply one sampled fiberport result with include_higher, without overrides');
  const {wavelength_nm,radius_nm,n_core,n_clad,forward,source}=imported?port:input;
  if (typeof source!=='string'||!source.trim()||!forward||typeof forward!=='object')
    throw new RangeError('need source and forward launch amplitudes');
  const spec={wavelength_nm,radius_nm,n_core,n_clad};
  const {gram,beta,names,V,status,single_mode}=receiver(spec,sector,panels);
  if (imported) {
    if (![port.mode_names,forward,port.beta_rad_per_nm].every(x=>Array.isArray(x)&&x.length===names.length)||
        !names.every((n,i)=>port.mode_names[i]===n&&positive(port.beta_rad_per_nm[i])&&
          Math.abs(port.beta_rad_per_nm[i]/beta[i]-1)<1e-12)||
        !(port.backward_W>=0)||![port.backward_W,port.unassigned_net_W].every(Number.isFinite))
      throw new RangeError('inconsistent launch port basis or residuals');
  } else if (Array.isArray(forward)||Object.keys(forward).some(k=>!names.includes(k)))
    throw new RangeError('unknown or unavailable mode in forward launch');
  const launch=names.map((n,i)=>imported?forward[i]:Object.hasOwn(forward,n)?forward[n]:[0,0]);
  if (!launch.every(pair)||!positive(power(launch))) throw new RangeError('need finite nonzero forward launch');
  const coarse=receiver(spec,sector,panels/2).gram;
  const max_gram_delta=Math.max(...gram.flatMap((row,i)=>row.map((g,j)=>Math.abs(g-coarse[i][j]))));
  const factors=beta.map(a=>beta.map(b=>sinc((a-b)*d)));
  const pairs=[];
  for (let i=0;i<beta.length;i++) for (let j=i+1;j<beta.length;j++) {
    const delta=beta[i]-beta[j],degenerate=i===0&&j===1;
    const resolved=!degenerate&&Math.abs(delta)>1e-12*Math.max(beta[i],beta[j]);
    pairs.push({modes:[names[i],names[j]],delta_beta_rad_per_nm:delta,
      status:degenerate?'degenerate':resolved?'resolved':'unresolved',
      beat_length_nm:resolved?tau/Math.abs(delta):null,mean_factor:factors[i][j]});
  }
  const samples=lengths_nm.map(length_nm=>{
    const v=launch.map(([x,y],i)=>{
      const phase=beta[i]*length_nm;
      if (!(phase<1e10)) throw new RangeError('phase exceeds numerical range');
      const c=Math.cos(phase),s=Math.sin(phase);
      return [x*c-y*s,x*s+y*c];
    });
    const result=observe(gram,v,factors),half=observe(coarse,v,factors);
    return {length_nm,forward:v,...result,sector_delta_W:result.sector_net_W-half.sector_net_W,
      mean_delta_W:result.mean_sector_net_W-half.mean_sector_net_W};
  });
  return {method:'uniform-fiber-sector',...spec,source,V,higher_status:status,single_mode,
    mode_names:names,beta_rad_per_nm:beta,launch,forward_W:power(launch),sector,half_range_nm:d,
    panels,max_gram_delta,gram,pairs,samples,
    ...(imported?{omitted:{backward_W:port.backward_W,unassigned_net_W:port.unassigned_net_W,
      window_response:port.window_response,disk_window:port.disk_window}}:{})};
};
