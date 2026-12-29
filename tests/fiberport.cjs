'use strict';
const fiberport=require('../os_photonics/fiberport.cjs');
const fiberhe=require('../os_photonics/fiberhe.cjs');
const focus=require('../os_photonics/focus.cjs');
function check(ok) { if (!ok) throw Error('unexpected fiber projection'); }
function near(x,y,t=1e-8) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const grid=x=>Array.from({length:8},()=>Array(12).fill([x,0]));
const input={wavelength_nm:1550,n_core:1.8,n_clad:1,radius_nm:350,
  focus:{na:0.9,n:1,focal_length_nm:10000,ex:grid(1),ey:grid(0)}};
const r=fiberport(input);

check(r.forward_to_pupil>0.77 && r.backward_to_pupil>0.02);
near(r.fine.forward[1][1],0,1e-18);

// Disk quadrature independent of the Bessel transform, split at the core.
function diskGrid(step,panels,angles,shift=0) {
  const points=[],areas=[];
  for (let panel=0;panel<panels;panel++) for (const [x,w] of [
    [0.8611363115940526,0.34785484513745385],[0.3399810435848563,0.6521451548625461]
  ]) for (const sign of [-1,1]) {
    const r=step*(panel+(1+sign*x)/2);
    for (let j=0;j<angles;j++) {
      const phi=2*Math.PI*(j+shift)/angles;
      points.push([r*Math.cos(phi),r*Math.sin(phi)]);
      areas.push(step*w*r*Math.PI/angles);
    }
  }
  return [points,areas];
}
const [points_nm,weights]=diskGrid(350,14,32);
const mx=fiberhe({...input,points_nm}),my=fiberhe({...input,points_nm,polarization_rad:Math.PI/2});
const source='synthetic mixed-direction trace';
const samples=mx.fields.map((f,i)=>{
  function mix(key,s) {
    return f[key].map(([x],j)=>[x,s*0.4*my.fields[i][key][j][0]]);
  }
  return {point_nm:f.point_nm,weight_nm2:weights[i],E_V_m:mix('E_V_m',1),H_A_m:mix('H_A_m',-1)};
});
const p=fiberport({...input,source,focus:undefined,samples});
near(p.forward[0][0],1,1e-5);
near(p.backward[1][1],0.4,1e-5);
near(p.forward[1][1],0,1e-6);
near(p.backward[0][0],0,1e-6);
near(p.input_net_W,0.84,1e-5);

// Same rays in direct space and analytic Hankel space. Includes
// displacement, complex cross-polarization and longitudinal fields.
const center_nm=[130,210,-180];
const beam={...input.focus,ex:Array(3).fill(grid(1)[0]),
  ey:Array(3).fill(grid(0)[0].map((_,i)=>[0,Math.sin(i*Math.PI/3)]))};
const direct=focus({...beam,wavelength_nm:1550,
  points_nm:points_nm.map(([x,y])=>[x+130,y+210,-180])});
const plane=direct.samples.map((f,i)=>({point_nm:points_nm[i],weight_nm2:weights[i],
  E_V_m:f.e_v_m,H_A_m:f.h_a_m}));
const mapped=fiberport({...input,source,focus:undefined,samples:plane});
const spectra=fiberport({...input,focus:beam,center_nm});
for (const name of ['forward','backward']) for (let j=0;j<2;j++) for (let l=0;l<2;l++)
  near(mapped[name][j][l]/Math.sqrt(spectra.pupil_W),spectra.coarse[name][j][l]/Math.sqrt(spectra.pupil_W),2e-5);
for (const bad of [{samples},{focus:undefined,samples:[{...samples[0],H_A_m:undefined}],source}]) {
  let failed=false;
  try {fiberport({...input,...bad});} catch {failed=true;}
  check(failed);
}

// Direct tilted plane. Rotate in the in-plane (3,4) direction by theta,
// leaving its orthogonal direction fixed. Center is in lab coordinates.
const theta=0.25,sn=Math.sin(theta),cs=Math.cos(theta);
const tilt_xy=[0.6*sn,0.8*sn];
const tilted=focus({...beam,wavelength_nm:1550,points_nm:points_nm.map(([x,y])=>{
  const a=0.6*x+0.8*y,b=-0.8*x+0.6*y;
  return [130+0.6*a*cs-0.8*b,210+0.8*a*cs+0.6*b,-180-a*sn];
})});
function tangential([x,y,z]) {
  const local=[[0,0],[0,0]];
  for (let k=0;k<2;k++) {
    const a=cs*(0.6*x[k]+0.8*y[k])-sn*z[k],b=-0.8*x[k]+0.6*y[k];
    local[0][k]=0.6*a-0.8*b;
    local[1][k]=0.8*a+0.6*b;
  }
  return local;
}
const trace=tilted.samples.map((f,i)=>({point_nm:points_nm[i],weight_nm2:weights[i],
  E_V_m:tangential(f.e_v_m),H_A_m:tangential(f.h_a_m)}));
const disk=fiberport({...input,source,focus:undefined,samples:trace});
const angular=fiberport({...input,focus:beam,center_nm,tilt_xy});
for (const name of ['forward','backward']) for (let j=0;j<2;j++) for (let l=0;l<2;l++)
  near(disk[name][j][l]/Math.sqrt(angular.pupil_W),angular.coarse[name][j][l]/Math.sqrt(angular.pupil_W),2e-5);

function trial(tilt_xy,max_relative_drop=0.05) {
  return fiberport({...input,tilt_xy,max_relative_drop}).alignment;
}
const along=trial([0.25,0]),across=trial([0,0.25]);
check(along.status==='outside' && across.status==='within');
near(along.relative_drop,trial([-0.25,0]).relative_drop);
near(along.centered_forward_to_pupil,r.forward_to_pupil);
check(trial([0.25,0],0.055).status==='unresolved');
const shifted=fiberport({...input,center_nm,max_relative_drop:0.01});
near(shifted.alignment.relative_drop,1-shifted.forward_to_pupil/r.forward_to_pupil);
for (const bad of [{tilt_xy:[0.45,0]},{tilt_xy:[0]},{max_relative_drop:1},
  {source,samples,focus:undefined,tilt_xy}]) {
  let failed=false;
  try {fiberport({...input,...bad});} catch {failed=true;}
  check(failed);
}
const dense=x=>Array.from({length:32},()=>Array(48).fill([x,0]));
for (const [tilt_xy,base] of [[[0.25,0],along],[[0,0.25],across]]) {
  const finer=fiberport({...input,focus:{...input.focus,ex:dense(1),ey:dense(0)},
    tilt_xy,max_relative_drop:0.05}).alignment;
  check(finer.status===base.status && finer.drop_drift<base.drop_drift/10);
  near(finer.relative_drop,base.relative_drop,0.001);
}
// An odd pupil gives no on-axis reference.
const odd=grid(1).map(row=>row.map((_,i)=>[Math.cos(i*Math.PI/6),0]));
const dark=fiberport({...input,focus:{...input.focus,ex:odd},center_nm,max_relative_drop:0.05});
check(dark.alignment.status==='unresolved' && dark.alignment.relative_drop===null);

// Mixed bidirectional HE11, TE01 and TM01 in a guide above cutoff.
const fiberhigher=require('../os_photonics/fiberhigher.cjs');
const guide={wavelength_nm:1550,n_core:1.8,n_clad:1,radius_nm:500};
const [coords,areas]=diskGrid(250,28,16,0.5);
const basis=[0,Math.PI/2].map(polarization_rad=>
  fiberhe({...guide,polarization_rad,points_nm:coords}));
basis.push(...fiberhigher({...guide,points_nm:coords}).modes);
const forward=[[0.5,0],[0,0.2],[0.3,0.4],[-0.5,0.1]];
const backward=[[0,0.2],[-0.1,0],[0.2,-0.1],[0,0.3]];
const mixed=coords.map((point_nm,i)=>{
  function combine(key,sign) {
    return [0,1].map(j=>[0,1].map(k=>basis.reduce((a,m,b)=>
      a+(forward[b][k]+sign*backward[b][k])*m.fields[i][key][j][0],0)));
  }
  return {point_nm,weight_nm2:areas[i],
    E_V_m:combine('E_V_m',1),H_A_m:combine('H_A_m',-1)};
});
const request={...guide,samples:mixed,source:'known four-mode superposition',include_higher:true};
const all=fiberport(request);
check(all.mode_names.join(',')==='HE11_x,HE11_y,TE01,TM01' && !all.single_mode);
for (const [name,expected] of [['forward',forward],['backward',backward]]) {
  for (let j=0;j<4;j++) for (let k=0;k<2;k++) near(all[name][j][k],expected[j][k],1e-5);
}
near(all.forward_W,0.80,1e-5);
near(all.backward_W,0.19,1e-5);
near(all.input_net_W,0.61,1e-5);
near(all.unassigned_net_W,0,1e-5);
check(all.window_response.max_forward_error<1e-5);
const basic=fiberport({...request,include_higher:false});
near(basic.unassigned_net_W,0.37,1e-5);
check(basic.forward.length===2);

// Remove a quadrant. Predict the signed leakage for a pure forward
// TE01 field without fitting the sampled data.
const partial=mixed.map((s,i)=>({...s,...basis[2].fields[i]}))
  .filter(({point_nm:[x,y]})=>x<0||y<0);
const crop=fiberport({...request,samples:partial});
check(crop.window_response.max_forward_error>0.2);
check(crop.window_response.max_backward_leakage>1e-3);
for (const name of ['forward','backward']) for (let i=0;i<4;i++)
  near(crop[name][i][0],crop.window_response[name][i][2],1e-12);

// An imposed third azimuthal harmonic lies outside this basis.
// No assumption that this prescribed trace solves a propagation problem.
const other=mixed.map((s,i)=>{
  const f=basis[2].fields[i],factor=Math.SQRT2*Math.cos(3*Math.atan2(s.point_nm[1],s.point_nm[0]));
  const scale=v=>v.map(z=>z.map(x=>factor*x));
  return {...s,E_V_m:scale(f.E_V_m),H_A_m:scale(f.H_A_m)};
});
const omitted=fiberport({...request,samples:other});
near(omitted.forward_W+omitted.backward_W,0,1e-22);
near(omitted.unassigned_net_W,1,1e-5);
const below=fiberport({...input,source,focus:undefined,samples,include_higher:true});
check(below.higher_status==='below_cutoff'&&below.single_mode&&below.forward.length===2);
near(below.forward_W,p.forward_W);
const edge=fiberport({...request,radius_nm:guide.radius_nm*all.cutoff_V/all.V,samples:mixed.slice(0,8)});
check(edge.higher_status==='cutoff_band'&&edge.single_mode===null&&edge.forward.length===2);
for (const bad of [{...input,include_higher:true},{...request,include_higher:'yes'}]) {
  let failed=false;
  try {fiberport(bad);} catch {failed=true;}
  check(failed);
}

// Conditional exterior error based on the unsigned E,H norm. The
// synthetic four-mode field is known out to 14 core radii.
const Z=376.730313668;
function norm(samples) {
  const sq=z=>z[0]**2+z[1]**2;
  return samples.reduce((a,{E_V_m:E,H_A_m:H,weight_nm2:w})=>
    a+w*1e-18*((sq(E[0])+sq(E[1]))/Z+Z*(sq(H[0])+sq(H[1])))/4,0);
}
const inside=mixed.slice(0,256),outside=mixed.slice(256);
const disk_window={radius_nm:1000,source:'synthetic annulus with 1e-6 W margin',
  exterior_norm_limit_W:norm(outside)+1e-6};
const cut=fiberport({...request,samples:inside,disk_window});
const limits=cut.disk_window;
check(limits.status==='conditional'&&limits.max_gram_error<1e-6);
near(limits.input_norm_W,norm(inside));
for (const [name,P] of [['forward_W',0.8],['backward_W',0.19]])
  check(limits[name][0]<=P&&limits[name][1]>=P);
for (let j=0;j<4;j++) {
  const ring=basis[j].fields.slice(256).map((f,i)=>({...f,weight_nm2:outside[i].weight_nm2}));
  near(limits.modal_tail_norm_W[j],norm(ring),1e-7);
  near(limits.modal_tail_W[j],1-cut.modal_window_W[j],1e-7);
  for (const name of ['forward','backward']) {
    const diff=cut[name][j].map((v,i)=>v-all[name][j][i]);
    check(Math.hypot(...diff)<=limits.amplitude_error_sqrt_W[j]);
  }
}
// The Riesz representer of the forward TM01 functional on the
// exterior reaches the bound. Verify by direct annular quadrature.
const dual=basis[3].fields.slice(256).map(({point_nm,E_V_m:E,H_A_m:H},i)=>({
  point_nm,weight_nm2:outside[i].weight_nm2,
  E_V_m:[H[1].map(x=>Z*x),H[0].map(x=>-Z*x)],
  H_A_m:[E[1].map(x=>-x/Z),E[0].map(x=>x/Z)]
}));
const sharp=fiberport({...request,samples:dual});
near(sharp.forward[3][0],Math.sqrt(norm(dual)*limits.modal_tail_norm_W[3]),1e-7);
// Zero H can arise at a standing-wave plane. Net power alone cannot
// bound either projection.
const standing=fiberport({...request,samples:dual.map(s=>({...s,H_A_m:[[0,0],[0,0]]}))});
near(standing.input_net_W,0);
check(standing.forward_W>0.001);
near(standing.forward_W,standing.backward_W);

const missing=fiberport({...request,samples:inside,disk_window:{radius_nm:1000}});
check(missing.disk_window.status==='missing_exterior_limit'&&!missing.disk_window.forward_W);
const hole=fiberport({...request,samples:inside.slice(20),disk_window});
check(hole.disk_window.status==='unresolved_quadrature'&&!hole.disk_window.forward_W);
for (const bad of [{...input,disk_window},{...request,disk_window},
    {...request,samples:inside,disk_window:{...disk_window,source:''}},
    {...request,samples:inside,disk_window:{...disk_window,exterior_norm_limit_W:-1}}]) {
  let failed=false;
  try {fiberport(bad);} catch {failed=true;}
  check(failed);
}
