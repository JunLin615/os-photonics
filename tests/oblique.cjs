'use strict';
const solve=require('../os_photonics/oblique.cjs');
const film=require('../os_photonics/film.cjs');
const normal=require('../os_photonics/anisotropic.cjs');
const zero=[0,0];
function near(actual,expected,tol=2e-11) {
  if (Array.isArray(expected)) {
    if (actual.length!==expected.length) throw Error('shape mismatch');
    expected.forEach((v,i)=>near(actual[i],v,tol));
  } else if (!Number.isFinite(actual) || Math.abs(actual-expected)>tol)
    throw Error('expected '+expected+', got '+actual);
}
function cis(phase) { return [Math.cos(phase),Math.sin(phase)]; }
function product([a,b],[c,d]) { return [a*c-b*d,a*d+b*c]; }

const base={wavelength_nm:600,incident_n:1.5,substrate_n:1.5,angle_deg:35};
const layer={n_o:1.5,n_e:1.7,axis:[1,1,1],thickness_nm:100};
// Propagating and evanescent exit ports with passive isotropic layers.
for (const substrate_n of [1,1.4]) {
  const input={...base,substrate_n,angle_deg:52,
    layers:[{n:1.25,thickness_nm:50},{n:[2,0.1],thickness_nm:120}]};
  const ref=['p','s'].map(polarization=>film({...input,polarization}));
  const result=solve({...input,layers:input.layers.map(l=>({...layer,n_o:l.n,n_e:l.n,
    thickness_nm:l.thickness_nm}))});
  for (const key of ['r','t']) near(result[key],[[ref[0][key],zero],[zero,ref[1][key]]]);
  for (const key of ['R','T','A']) near(result[key],ref.map(p=>p[key]));
  near(result.layer_A,input.layers.map((_,i)=>ref.map(p=>p.fields[i].A)));
}

const flat={...base,angle_deg:0,layers:[
  {n_u:[1.8,0.07],n_v:1.35,axis_deg:22,thickness_nm:120},
  {n_u:1.5,n_v:[1.9,0.02],axis_deg:-44,thickness_nm:75}]};
const known=normal(flat);
const recovered=solve({...flat,layers:flat.layers.map(l=>({
  n_e:l.n_u,n_o:l.n_v,axis:[...cis(l.axis_deg*Math.PI/180),0],thickness_nm:l.thickness_nm}))});
for (const key of ['r','t','R','T','layer_A']) near(recovered[key],known[key]);

// Both forward modes see n_o when the optic axis is parallel to k.
const theta=base.angle_deg*Math.PI/180;
const parallel=solve({...base,layers:[{...layer,axis:[Math.sin(theta),0,Math.cos(theta)]}]});
const phase=cis(2*Math.PI*1.5*Math.cos(theta)*100/600);
near(parallel.r,[[zero,zero],[zero,zero]]);
near(parallel.t,[[phase,zero],[zero,phase]]);

// In the incidence plane the extraordinary generator has an odd scalar
// shift -s eps_xz/eps_zz. Reversing s changes only that propagation phase.
const tilted={...base,layers:[{...layer,axis:[1,0,1]}]};
const pos=solve(tilted), neg=solve({...tilted,angle_deg:-35});
const ratio=(1.7**2-1.5**2)/(1.7**2+1.5**2);
near(pos.t[0][0],product(neg.t[0][0],cis(-2*1.5*Math.sin(theta)*ratio*2*Math.PI*100/600)));
near(pos.r,neg.r);

const mixed=solve({...base,incident_n:1,layers:[layer]});
near(mixed.A,zero);
near(mixed.balance_error,zero);
if (!(Math.hypot(...mixed.t[0][1])>0.01)) throw Error('missing polarization conversion');

for (const [invalid,reason] of [
  [{layers:[{...layer,axis:[0,0,0]}]},'axis'],
  [{layers:[{...layer,n_o:[1.5,0.4],thickness_nm:1e15}]},'phase scale'],
  [{substrate_n:[1.5,0.2]},'ports']]) {
  let message='';
  try { solve({...base,...invalid}); } catch(e) { message=e.message; }
  if (!message.includes(reason)) throw Error('expected '+reason+', got '+message);
}

// Strongly absorbing, isotropic second layer. Independent scalar recursion.
const opaque={...base,substrate_n:1.2,layers:[
  {n:[1.7,0.025],thickness_nm:80},{n:[1.6,0.2],thickness_nm:1e6}]};
const scalar=['p','s'].map(polarization=>film({...opaque,polarization}));
const thick=solve({...opaque,layers:opaque.layers.map(l=>({...layer,n_e:l.n,n_o:l.n,
  thickness_nm:l.thickness_nm}))});
for (const key of ['r','t']) near(thick[key],[[scalar[0][key],zero],[zero,scalar[1][key]]]);
for (const key of ['R','T','A']) near(thick[key],scalar.map(p=>p[key]));
near(thick.layer_A,opaque.layers.map((_,i)=>scalar.map(p=>p.fields[i].A)));

// One eigenpolarization survives. Compare all complex coefficients against
// an independent normal-incidence principal-axis recursion.
const polarizer={...flat,layers:[flat.layers[0],
  {n_u:1.7,n_v:[1.5,0.4],axis_deg:39,thickness_nm:10000},flat.layers[1]]};
const reference=normal(polarizer);
const converted=solve({...polarizer,layers:polarizer.layers.map(l=>({
  n_e:l.n_u,n_o:l.n_v,axis:[...cis(l.axis_deg*Math.PI/180),0],thickness_nm:l.thickness_nm}))});
if (!(Math.hypot(...converted.t[0][1])>0.2)) throw Error('lost transparent mode');
for (const key of ['r','t','R','T','layer_A']) near(converted[key],reference[key]);

// Tilted axis, oblique incidence. Compare against unequal physical slices,
// and check port-weighted reciprocity under transverse wavevector reversal.
const lossy={...layer,n_o:[1.5,0.4],thickness_nm:10000};
const sample=solve({...base,layers:[lossy]});
const split=solve({...base,layers:[2713,7287].map(thickness_nm=>({...lossy,thickness_nm}))});
for (const key of ['r','t','R','T','A']) near(sample[key],split[key]);
near(sample.balance_error,zero);
const reversed=solve({...base,layers:[lossy],angle_deg:-35});
near(sample.r[0][1],reversed.r[1][0].map(v=>v*Math.cos(theta)**2));
if (!(Math.hypot(...sample.r[0][1])>0.05 && sample.T.every(x=>x<1e-28)))
  throw Error('unexpected reflection conversion or attenuation');
if (!(sample.diagnostics.layer_doublings[0]>0 && sample.diagnostics.max_transfer_condition<3))
  throw Error('unsafe short-step transfer');

// Evanescent tunnelling is tiny but resolvable for a thick lossless gap.
const gap={...base,angle_deg:55,layers:[{n:1,thickness_nm:5000}]};
const tunnelling=solve({...gap,layers:[{...layer,n_o:1,n_e:1,thickness_nm:5000}]});
near(tunnelling.A,zero);
for (const [j,polarization] of ['p','s'].entries()) {
  const exact=film({...gap,polarization});
  near(tunnelling.T[j]/exact.T,1);
  near(tunnelling.t[j][j].map(v=>v/Math.sqrt(exact.T)),exact.t.map(v=>v/Math.sqrt(exact.T)));
}

// An isolated oscillator along one axis reduces to a uniaxial film.
{
  const terms=[{axis:[1,2,3],term:[.06,560,.14]}]
  const spec={source:'synthetic',epsilon_inf:2.25,valid_nm:[480,700],terms}
  const evaluate=(w,L)=>solve({...base,wavelength_nm:w,
    layers:[{oriented_lorentz:L,thickness_nm:180}]})
  for(const w of [480,560,700]) {
    const scalar={source:spec.source,model:'lorentz',epsilon_inf:2.25,
      valid_nm:spec.valid_nm,terms:[terms[0].term]}
    const ref=solve({...base,wavelength_nm:w,layers:[{axis:terms[0].axis,n_o:1.5,
      n_e:scalar,thickness_nm:180}]})
    const single=evaluate(w,spec)
    const split=evaluate(w,{...spec,terms:[1,-1].map(sign=>({
      axis:[sign,2*sign,3*sign],term:[.03,560,.14]}))})
    for(const key of ['r','t','A']) {
      near(single[key],ref[key])
      near(split[key],ref[key])
    }
  }
  for(const [w,L] of [[479,spec],[600,{...spec,source:''}],
      [600,{...spec,terms:[{axis:[1,0,0],term:[.02,560,-.1]}]}]]) {
    let failed=false
    try{evaluate(w,L)}catch{failed=true}
    if(!failed)throw Error('Invalid oriented oscillator')
  }
}
