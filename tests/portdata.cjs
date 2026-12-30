'use strict';

const portdata = require('../os_photonics/portdata.cjs');
const ports = require('../os_photonics/ports.cjs');
const multiport = require('../os_photonics/multiport.cjs');
const network = require('../os_photonics/network.cjs');
function near(x,y,tol=1e-11) {
  if (!Number.isFinite(x) || Math.abs(x-y)>tol) throw Error(x+' differs from '+y);
}
function check(ok) {
  if (!ok) throw Error('unexpected reference-plane diagnostic');
}
const zero = [0,0], one = [1,0];
const base = {wavelength_nm:1000,channels:['L0','R0'],source:'synthetic',propagation_source:'synthetic',
  reference_planes_nm:[0,1000],target_planes_nm:[-250,1300],outward_sign:[-1,1],
  beta_rad_m:[2e6*Math.PI,4e6*Math.PI],alpha_power_m_inv:[1e6,2e6],
  S:[[[0.6,0],[0,0.8]],[[0,0.8],[0.6,0]]]};
const moved = portdata(base);
check(moved.before.unitary && !moved.after.unitary && moved.after.passive && moved.after.reciprocal);
near(moved.S[0][0][0],-0.6*Math.exp(-0.25));

// Compare an independent scattering cascade through the same two access sections.
const path = (j,length_nm) => ({length_nm,beta_rad_m:base.beta_rad_m[j],
  alpha_power_m_inv:base.alpha_power_m_inv[j]});
const cascade = ports({basis:'TE',wavelength_nm:1000,
  sections:[path(0,250),{S:base.S,source:'synthetic'},path(1,300)]});
moved.S.flat(2).forEach((x,i) => near(x,cascade.S.flat(2)[i]));
const reverse = {...moved,target_planes_nm:base.reference_planes_nm,absolute_error:0.01};
const restored = portdata(reverse);
restored.S.flat(2).forEach((x,i) => near(x,base.S.flat(2)[i]));
near(restored.max_amplitude_factor,Math.exp(0.6));
near(restored.absolute_error_bounds[1][1],0.01*Math.exp(0.6));

// Deliberately perturb measurement, delay, loss and length within the bounds.
const bounded = portdata({...reverse,extension_error_nm:[1,1],
  beta_error_rad_m:[1000,1000],alpha_error_power_m_inv:[100,100]});
const changed = portdata({...reverse,S:moved.S.map(r => r.map(([x,y]) => [x+0.01,y])),
  target_planes_nm:[1,999],beta_rad_m:base.beta_rad_m.map(x => x+1000),
  alpha_power_m_inv:base.alpha_power_m_inv.map(x => x+100)});
changed.S.forEach((r,i) => r.forEach(([x,y],j) =>
  check(Math.hypot(x-base.S[i][j][0],y-base.S[i][j][1])<=bounded.absolute_error_bounds[i][j])));
check(!portdata({...base,target_planes_nm:[250,700]}).after.passive);

// Directly consume a three-channel multiport fit. A lossless shift preserves gain.
const axes = [[one,zero,zero],[zero,one,zero],[zero,zero,one]];
const fit = multiport({channels:['L0','L1','R0'],source:'synthetic',wavelength_nm:1000,
  trials:axes.map((incident,i) => ({incident,outgoing:axes[(i+1)%3]}))});
const shift = portdata({...fit,reference_planes_nm:[0,0,50],target_planes_nm:[-20,-20,90],
  propagation_source:'synthetic',outward_sign:[-1,-1,1],beta_rad_m:[1e6,1.5e6,2e6]});
check(!shift.after.reciprocal && shift.after.unitary);
near(shift.before.max_power_gain,shift.after.max_power_gain);

// Table rows with wavelength-dependent constants can feed network directly.
const {wavelength_nm,S,...settings} = base;
const table = portdata({...settings,samples:[{wavelength_nm,S},{wavelength_nm:1100,S,beta_rad_m:[1e6,1e6]}]});
const predicted = network({...table,kind:'calculated',wavelengths_nm:[1000,1100]});
near(predicted.predictions[0].S[0][0][0],moved.S[0][0][0]);
near(predicted.predictions[1].S[0][0][0],0.6*Math.exp(-0.25)*Math.cos(0.5));
for (const options of [{outward_sign:[1,0]},{S:[[0,1],[1,0]]},{alpha_power_m_inv:[-1,0]},
  {beta_rad_m:[1]},{alpha_power_m_inv:[1e15,0]},{absolute_error:-1},
  {reference_planes_nm:[1,NaN]},{propagation_source:''}]) {
  let failed = false;
  try { portdata({...base,...options}); } catch(e) { failed = e instanceof TypeError || e instanceof RangeError; }
  check(failed);
}

// External reflection = 0.6 + (0.8i)^2 * D/(1 - 0.6 D).
// A device reflector D=0.5 therefore looks like 1/7 at the probe.
const probe={wavelength_nm:1000,source:'synthetic probe',propagation_source:'fixture calibration',
  channels:['P'],outward_sign:[-1],reference_planes_nm:[-10],target_planes_nm:[0],
  S:[[[1/7,0]]],absolute_error:.001,fixtures:[{source:'synthetic mirror',channel:'P',
    wavelength_nm:1000,reference_planes_nm:[-10,0],S:base.S,absolute_error:0}]};
const recovered=portdata(probe);
check(recovered.status==='solved'&&recovered.after.passive);
near(recovered.S[0][0][0],.5);
near(recovered.S[0][0][1],0);
for (const sign of [-1,1]) {
  const m=1/7+sign*.001;
  const d=(.6-m)/(1-.6*m);
  check(Math.abs(d-.5)<=recovered.S_error_frobenius_bound+1e-14);
}

// Distinct asymmetric probes around a two-port, using the independent
// star product in left-to-right order. Reverse both right probe indices.
const left=[[[.12,.03],[.5,.1]],[[.43,-.2],[-.1,.2]]];
const right=[[[.08,-.1],[.34,.4]],[[.25,.3],[.17,.06]]];
const device=[[[.18,.03],[.4,-.2]],[[.43,.14],[-.21,.04]]];
function instrument(l,d,r) {
  return ports({basis:'TE',wavelength_nm:1000,
    sections:[l,d,r].map(S=>({source:'synthetic independent cascade',S}))}).S;
}
const reflected={...probe,channels:['L','R'],reference_planes_nm:[-10,40],
  target_planes_nm:[0,30],outward_sign:[-1,1],S:instrument(left,device,right),
  fixtures:[{...probe.fixtures[0],channel:'L',S:left,absolute_error:.0005},
    {...probe.fixtures[0],channel:'R',reference_planes_nm:[40,30],
     S:right.slice().reverse().map(row=>row.slice().reverse()),absolute_error:.0005}]};
const two=portdata(reflected);
check(two.status==='solved'&&two.after.passive&&!two.after.reciprocal);
two.S.flat(2).forEach((v,i)=>near(v,device.flat(2)[i]));
const perturb=M=>M.map(row=>row.map(([x,y])=>[x+.0003,y-.0004]));
const biased=portdata({...reflected,S:perturb(reflected.S),
  fixtures:reflected.fixtures.map(f=>({...f,S:perturb(f.S)}))});
const error=Math.hypot(...biased.S.flat(2).map((v,i)=>v-device.flat(2)[i]));
check(error>.001&&error<biased.S_error_frobenius_bound);

// A nearly opaque fixture can hide a zero device launch inside the
// measurement error, even with a finite transmission calibration.
const weak={...probe.fixtures[0],S:[[zero,[.1,0]],[[.1,0],[.5,0]]]};
const hidden=portdata({...probe,S:[[[-.0199,0]]],fixtures:[weak]});
check(hidden.status==='unresolved'&&hidden.S===null&&hidden.launch_error_bound>hidden.min_launch_singular_value);
check(portdata({...probe,fixtures:[{...weak,absolute_error:.1}]}).status==='unresolved');
for (const patch of [{absolute_error:-1},{beta_rad_m:[1]},{fixtures:[]},
    {fixtures:[{...weak,wavelength_nm:999}]},{fixtures:[{...weak,reference_planes_nm:[0,-10]}]}]) {
  let failed=false;
  try {portdata({...probe,...patch});} catch {failed=true;}
  check(failed);
}

// Reciprocal orthogonal rotation U with D=diag(.2,.8) gives the
// independent analytic measurement U^T D U.
const o=[0,0],a=[.8,0],b=[.6,0],c=[-.6,0];
const joint={source:'synthetic rotation',wavelength_nm:1000,absolute_error:0,
  channels:['p','q','L','R'],reference_planes_nm:[-10,40,0,30],
  S:[[o,o,a,b],[o,o,c,a],[a,c,o,o],[b,a,o,o]]};
const q={source:'synthetic return',propagation_source:'joint probe calibration',
  wavelength_nm:1000,channels:['p','q'],outward_sign:[-1,1],
  reference_planes_nm:[-10,40],target_planes_nm:[0,30],
  S:[[[.416,0],[.288,0]],[[.288,0],[.584,0]]],absolute_error:.001,
  coupled_fixture:joint};
const result=portdata(q);
check(result.status==='solved'&&result.channels.join(',')==='L,R'&&result.fixture_diagnostics.unitary);
result.S.flat(2).forEach((x,i)=>near(x,[.2,0,0,0,0,0,.8,0][i]));
near(result.S_error_frobenius_bound,.002);
const {coupled_fixture,...simple}=q;
const uncoupled=portdata({...simple,fixtures:q.channels.map((channel,i)=>({
  source:'ignoring mixing',channel,wavelength_nm:1000,absolute_error:0,
  reference_planes_nm:[q.reference_planes_nm[i],q.target_planes_nm[i]],S:[[o,a],[a,o]]}))});
near(uncoupled.S[0][1][0],.45);

// Use independent circuit elimination for general nonsymmetric complex
// mixing, fixture reflection and repeated device returns.
const circuit=require('../os_photonics/circuit.cjs');
const fixture={...joint,absolute_error:.0001,S:[
  [[.04,.03],o,[.42,.11],[.12,-.08]],
  [[.05,-.01],[.09,0],[-.15,.06],[.55,-.1]],
  [[.6,.1],[.03,.08],[.13,.05],[-.05,.09]],
  [[.15,.2],[.48,-.1],[.03,-.04],[.16,.05]]]};
function wire(fixture,S) {
  return circuit({wavelength_nm:1000,components:[fixture,
    {source:'synthetic device',channels:['x','y'],reference_planes_nm:fixture.reference_planes_nm.slice(2),S}],
    links:[{source:'ideal',channels:['L','x'],through:one},
           {source:'ideal',channels:['R','y'],through:one}]}).S;
}
const observed=wire(fixture,device);
const solved=portdata({...q,coupled_fixture:fixture,S:observed});
solved.S.flat(2).forEach((x,i)=>near(x,device.flat(2)[i]));
const perturbed=portdata({...q,S:perturb(observed),coupled_fixture:{...fixture,
  S:fixture.S.map(row=>row.map(([x,y])=>[x+.00006,y-.00008]))}});
const drift=Math.hypot(...perturbed.S.flat(2).map((x,i)=>x-device.flat(2)[i]));
check(drift>.0001&&drift<perturbed.S_error_frobenius_bound);

// Every individual probe transmits, but only the in-phase mode passes.
// An antisymmetric return is invisible regardless of measurement precision.
const h=[.5,0],minus=[-.5,0];
const blind={...joint,S:[[o,o,h,h],[o,o,h,h],[h,h,o,o],[h,h,o,o]]};
const dark=wire(blind,[[h,minus],[minus,h]]);
const noReturn=wire(blind,[[o,o],[o,o]]);
dark.flat(2).forEach((x,i)=>near(x,noReturn.flat(2)[i]));
const missing=portdata({...q,coupled_fixture:blind,S:dark,absolute_error:0});
check(missing.status==='unresolved'&&missing.S===null);
near(missing.reverse_singular_values.min,0);
check(portdata({...q,coupled_fixture:{...joint,absolute_error:.51}}).status==='unresolved');
for (const patch of [{channels:['q','p','L','R']},{reference_planes_nm:[-10,40,30,0]},
    {absolute_error:-1},{wavelength_nm:1500},{S:joint.S.slice(1)}]) {
  let failed=false;
  try {portdata({...q,coupled_fixture:{...joint,...patch}});} catch {failed=true;}
  check(failed);
}

// The unit launch and return analyzer are both (1,i)/sqrt(2).
// D and D plus any orthogonal projector give the same measurement.
{
const z=[0,0],s=Math.SQRT1_2,a=[s,0],b=[0,s],c=[0,-s];
const f={channels:['p','q','L','R'],source:'synthetic quadrature probe',
  wavelength_nm:1000,reference_planes_nm:[0,0,10,10],absolute_error:0,
  S:[[z,z,a,c],[z,z,z,z],[a,z,z,z],[b,z,z,z]]};
const request={channels:['p','q'],source:'synthetic observed return',
  propagation_source:'exact fixture',reference_planes_nm:[0,0],target_planes_nm:[10,10],
  outward_sign:[-1,-1],wavelength_nm:1000,absolute_error:.001,coupled_fixture:f,
  S:[[[.3,.4],z],[z,z]]};
const r=portdata(request);
const v=r.observable;
check(r.S===null&&v.status==='projected'&&v.inputs.length===1&&v.outputs.length===1);
near(v.inputs[0].mode[1][1],s);
near(v.outputs[0].mode[1][1],s);
near(v.projected_S[0][0][0],.3);
near(v.projected_S[0][0][1],.4);
near(v.absolute_error_bounds[0][0],.001);
const A=[.15,.2],B=[.2,-.15];
for (const d of [0,.25]) {
  const D=[[[A[0]+d,A[1]],[B[0],B[1]+d]],[[-B[0],-B[1]-d],[A[0]+d,A[1]]]];
  wire(f,D).flat(2).forEach((x,i)=>near(x,request.S.flat(2)[i]));
}
const wrong=portdata({...request,S:[[[.3,.4],z],[z,one]]});
check(wrong.observable.status==='unresolved'&&wrong.observable.projected_S===null);
const uncertain=portdata({...request,coupled_fixture:{...f,absolute_error:1e-6}});
check(uncertain.observable.projected_S===null);
}

// If an unobserved wave feeds a visible incident channel, even
// the visible reflection coefficient need not be identifiable.
const feedbackProbe={...joint,S:[[o,o,h,o],[o,o,o,o],[h,o,o,h],[o,o,o,o]]};
const returnA=wire(feedbackProbe,[[[.4,0],o],[o,o]]);
const returnB=wire(feedbackProbe,[[[.32,0],o],[[.4,0],o]]);
returnA.flat(2).forEach((x,i)=>near(x,returnB.flat(2)[i]));
const blocked=portdata({...q,coupled_fixture:feedbackProbe,S:returnA,absolute_error:0});
check(blocked.S===null&&blocked.observable.projected_S===null);
near(blocked.observable.hidden_feedback_norm,.5);
near(blocked.observable.observed[0][0][0],.2);

// In contrast, a measured return can be used to recover the drive.
// An in-phase subspace sees reflection 0.4 with 0.5 feedback.
const visibleFeedback={...joint,S:[[o,o,h,o],[o,o,o,o],[h,o,h,o],[o,o,o,o]]};
const reflectedVisible=wire(visibleFeedback,[[[.4,0],o],[o,o]]);
const partial=portdata({...q,coupled_fixture:visibleFeedback,S:reflectedVisible,absolute_error:0});
near(partial.observable.projected_S[0][0][0],.4);
near(partial.observable.inputs[0].witness[0][0],1.6);
const noisy=portdata({...q,coupled_fixture:visibleFeedback,S:reflectedVisible});
check(noisy.observable.status==='unresolved'&&noisy.observable.projected_S===null);

// A dependent incident pair with two independent complex receivers.
// The second receiver witness must remove the first using conjugation.
const asymmetric={...joint,S:[
  [o,o,h,o],[o,o,[0,.2],[.3,0]],
  [h,[0,.2],o,o],[o,o,o,o]]};
const partialPair=portdata({...q,coupled_fixture:asymmetric,
  S:wire(asymmetric,device),absolute_error:0}).observable;
check(partialPair.status==='projected'&&partialPair.inputs.length===1&&partialPair.outputs.length===2);
for (const i of [0,1]) partialPair.projected_S[i][0].forEach((v,j)=>near(v,device[i][0][j]));
