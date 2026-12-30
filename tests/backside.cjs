'use strict';

const backside = require('../os_photonics/backside.cjs');
const film = require('../os_photonics/film.cjs');
function near(x,y,tol=2e-12) {
  if (!(Math.abs(x-y) <= tol)) throw new Error(x+' differs from '+y);
}

const slab = {wavelength_nm:600, polarization:'s', substrate_n:1.5,
              substrate_thickness_nm:1e6, coherence:0};
near(backside(slab).R,1/13);
near(backside(slab).T,12/13);
near(backside({...slab,coherence:1}).R,0);
const P = 0.8;
const lossy = backside({...slab,alpha_power_m_inv:-Math.log(P)*1000});
near(lossy.T,0.96**2 * P / (1 - 0.04**2 * P**2));
near(lossy.substrate_A,0.96*(1-P)/(1-0.04*P));
near(lossy.balance_error,0);

// Integrate coherent full-stack results over substrate thickness offsets.
// Here attenuation vanishes in the spacer so this changes only phase.
function ensemble(input, count, resolved) {
  const {substrate_n:n, substrate_thickness_nm:d, angle_deg, wavelength_nm,
    layers, back_layers, incident_n, coherence:mu, exit_n} = input;
  const q = Math.sqrt(n*n - (incident_n*Math.sin(angle_deg*Math.PI/180))**2);
  const sum = {R:0,T:0,front_A:0,back_A:0};
  for (let j=0;j<count;j++) {
    const theta = 2*Math.PI*j/count;
    const weight = mu === 1 ? 1 : (1-mu*mu)/(1+mu*mu-2*mu*Math.cos(theta))/count;
    const thickness_nm = d + wavelength_nm*j/(2*q*count);
    const f = film({...input, substrate_n:exit_n,
      layers:[...layers,{n,thickness_nm},...back_layers]});
    sum.R += weight*f.R;
    sum.T += weight*f.T;
    f.fields.forEach(({A},i) => {
      if(resolved)resolved[i]+=weight*A;
      if (i < layers.length) sum.front_A += weight*A;
      if (i > layers.length) sum.back_A += weight*A;
    });
  }
  return sum;
}

for (const polarization of ['s','p']) {
  for (const coherence of [0,0.65,1]) {
    const input = {...slab, polarization, coherence, incident_n:1.2, exit_n:1.1,
      substrate_thickness_nm:12030, angle_deg:-49,
      layers:[{n:[1.9,0.12],thickness_nm:88},{n:1.38,thickness_nm:61}],
      back_layers:[{n:[2.2,0.09],thickness_nm:62},{n:1.65,thickness_nm:110}]};
    const direct = backside(input);
    const reference = ensemble(input, coherence === 1 ? 1 : 128);
    for (const key of Object.keys(reference)) near(direct[key],reference[key]);
    near(direct.balance_error,0);
    near(backside({...input,alpha_power_m_inv:2e4}).balance_error,0);
  }
}
const matched = backside({...slab,incident_n:1.5,exit_n:1.5,angle_deg:60,alpha_power_m_inv:1000});
near(matched.T,Math.exp(-2));
for (const options of [{substrate_n:[1.5,0.01]}, {substrate_n:0.6,angle_deg:60},
                        {coherence:1.1}, {alpha_power_m_inv:-1}, {substrate_thickness_nm:0}]) {
  let failed = false;
  try { backside({...slab,...options}); } catch(e) { failed = e instanceof RangeError; }
  if (!failed) throw Error('invalid configuration accepted');
}

// Independent full-stack quadrature for each lossy layer, including
// a low-index evanescent spacer and an attenuated returning beam.
for(const polarization of ['s','p'])for(const coherence of [0,.41,1]){
  const input={...slab,polarization,coherence,incident_n:1.5,exit_n:1.45,
    angle_deg:50,substrate_thickness_nm:5100,layer_absorption:true,
    layers:[{n:[1.7,.04],thickness_nm:53},{n:1,thickness_nm:23},{n:[2,.12],thickness_nm:31}],
    back_layers:[{n:[1.8,.03],thickness_nm:81},{n:[2.3,.1],thickness_nm:49}]}
  const r=backside(input),ref=Array(6).fill(0)
  ensemble(input,coherence===1?1:64,ref)
  r.front_layers_A.forEach((v,i)=>near(v,ref[i]))
  r.back_layers_A.forEach((v,i)=>near(v,ref[4+i]))
  for(const alpha_power_m_inv of [0,2e5]){
    const z=backside({...input,alpha_power_m_inv})
    for(const e of z.layer_closure)near(e,0)
  }
}

// Split each coating into two explicit films and average full stacks.
// The randomized spacer length does not change the coating coordinates.
for(const polarization of ['s','p']) {
  const device={...slab,angle_deg:35,polarization,coherence:.4,depth_cells:6,
    substrate_thickness_nm:120,incident_n:1,exit_n:1,
    layers:[{n:[2,.22],thickness_nm:120}],back_layers:[{n:[1.6,.08],thickness_nm:120}]}
  const split=layers=>Array(2).fill({...layers[0],thickness_nm:60})
  const ref=Array(5).fill(0)
  ensemble({...device,layers:split(device.layers),back_layers:split(device.back_layers)},64,ref)
  const result=backside(device).depth
  const expected=[ref[0],ref[1],0,0,ref[3],ref[4]]
  expected.forEach((v,j)=>near(v,result.fractions[j]))
  const attenuated=backside({...device,alpha_power_m_inv:1e6,depth_cells:17})
  near(attenuated.depth.closure,0)
}

// Independent single-pass first moment and convergence of cell
// midpoints for an oblique coated spacer with a lossy evanescent layer.
{
  const slab1=backside({...slab,incident_n:1.5,exit_n:1.5,depth_cells:4,alpha_power_m_inv:1000})
  near(slab1.depth.moment_nm,1e6/Math.E,1e-8)
  const case1={...slab,incident_n:1.5,exit_n:1.5,substrate_thickness_nm:120,
    angle_deg:50,coherence:.42,alpha_power_m_inv:3000,layers:[{n:[1,.02],thickness_nm:87}],
    back_layers:[{n:[1.8,.03],thickness_nm:81}]}
  for(const polarization of ["s","p"]){
    const errors=[128,256,512].map(depth_cells=>{
      const d=backside({...case1,depth_cells,polarization}).depth
      return Math.abs(d.moment_nm-d.midpoint_nm)
    })
    if(!(errors[2]<errors[0]/4&&errors[2]<2e-4))throw Error("heat moment")
  }
}

// Matched 600 nm layer, first order in extinction. Rear Fresnel
// r=-.2 and quarter-turn round trip give 1.04-.24 sin(4π z/600).
{
  const q={"wavelength_nm":600,"substrate_n":1,"exit_n":1.5,"polarization":"s","layers":[{"n":[1,1e-18],"thickness_nm":600}],"substrate_thickness_nm":75,"coherence":0.6,"depth_cells":9,"depth_sections":true};
  const unit=4*Math.PI*1e-18;
  for(const polarization of ["s","p"]){
    const r=backside({...q,polarization});
    near(r.front_A/unit,1.04);
    near(r.depth.moment_nm/unit,375*1.04-.24*600/(4*Math.PI));
    const cells=r.depth.elements[0].sections;
    for(const [j,{nodal}] of cells.entries()){
      const integral=1.04/8+.24/(4*Math.PI)*
        (Math.cos((j+1)*Math.PI/2)-Math.cos(j*Math.PI/2));
      near(r.depth.fractions[j]/unit,integral);
      near((nodal[0]+nodal[1])/unit,integral);
    }
    const moment=cells.reduce((a,{nodal:[x,y]},j)=>a+x*(675-75*j)+y*(600-75*j),0);
    near(moment/unit,r.depth.moment_nm/unit);
    r.face_balance_error.forEach(v=>near(v,0));
  }
}
