'use strict';
const circuit=require('../os_photonics/circuit.cjs');
const ports=require('../os_photonics/ports.cjs');
const ring=require('../os_photonics/ring.cjs');
function check(v) { if (!v) throw Error('circuit check failed'); }
function near(x,y,t=1e-11) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
function compare(x,y) {
  const a=x.flat(3), b=y.flat(3);
  check(a.length===b.length);
  a.forEach((v,i)=>near(v,b[i]));
}
const z=[0,0],o=[1,0],S=[[z,o],[o,z]];
const input={wavelength_nm:1000,components:[
  {source:'synthetic A',channels:['L','a'],reference_planes_nm:[0,1],S},
  {source:'synthetic B',channels:['b','R'],reference_planes_nm:[2,3],S}],
  links:[{source:'ideal splice',channels:['a','b'],through:o}]};
const result=circuit(input);

compare(result.S,S);
check(result.passive && result.unitary && result.reciprocal);

// Two independent pairings, a lossy phase delay and coherent excitation.
const mirror=[[ [0.6,0],[0,0.8] ],[ [0,0.8],[0.6,0] ]];
const sections=[{...input.components[0],S:mirror},
  {source:'synthetic middle',channels:['c','d'],reference_planes_nm:[1,2],S:mirror},
  {...input.components[1],S:mirror}];
const phase=0.7, amplitude=0.9;
const delay={length_nm:1000,beta_rad_m:phase*1e6,alpha_power_m_inv:-2e6*Math.log(amplitude)};
const incident=[[1,-0.3],[0.4,0.1]];
const cascade=ports({basis:'TE',wavelength_nm:1000,incident,
  sections:[sections[0],delay,sections[1],sections[2]]});
const joined=circuit({...input,power_operators:true,components:sections,incident,links:[
  {source:'splice',channels:['b','d'],through:o},
  {source:'delay',channels:['a','c'],through:[amplitude*Math.cos(phase),amplitude*Math.sin(phase)]}]});
compare(joined.S,cascade.S);
compare(joined.outgoing,cascade.outgoing);
near(joined.balance_error_W_m,0);
near(joined.link_losses_W_m[1],cascade.missing_W_m);
check(joined.feedback_residual<1e-12 && Math.max(...joined.basis_residuals)<1e-12);

// One four-port bus coupler with its two ring ports linked to each other.
function loop(K,turns,attenuation) {
  const t=[Math.sqrt(1-K),0], c=[0,Math.sqrt(K)];
  const angle=2*Math.PI*(turns-Math.round(turns));
  return circuit({wavelength_nm:1000,components:[
    {source:'synthetic bus',channels:['L','a','R','b'],reference_planes_nm:[0,0,0,0],
      S:[[z,z,t,c],[z,z,c,t],[t,c,z,z],[c,t,z,z]]}],
    links:[{source:'ring',channels:['a','b'],
      through:[attenuation*Math.cos(angle),attenuation*Math.sin(angle)]}]});
}
for (const turns of [10,10.125]) {
  const sample=ring({wavelengths_nm:[1000],length_nm:1000*turns,n_eff:1,
    coupling_power:0.36,alpha_power_m_inv:-2*Math.log(0.8)/(turns*1e-6)}).samples[0];
  const q=loop(0.36,turns,0.8);
  compare(q.S[1][0],sample.through);
  compare(q.internal[1].outgoing,sample.ring_after_bus);
  near(q.internal[1].outgoing_W_m,sample.buildup);
  near(q.link_losses_W_m[0],sample.loss_power);
  near(q.balance_error_W_m,0);
}
const resonant=loop(1e-7,10,1);
near(resonant.condition_inf,1);
check(resonant.inverse_gain_inf>1e7);
const pole=loop(0,10,1);
check(pole.status==='unresolved' && pole.S===null);

// Three external ports with a reciprocal tee and a terminated internal stub.
const junction=Array.from({length:4},(_,i) =>
  Array.from({length:4},(_,j) => [i===j ? -0.5 : 0.5,0]));
const tee=circuit({...input,components:[
  {source:'junction',channels:['u','v','w','a'],reference_planes_nm:[0,0,0,0],S:junction},
  {source:'load',channels:['b'],reference_planes_nm:[0],S:[[z]]}]});
near(tee.S[2][0][0],0.5);
near(tee.component_deficits_W_m[1],0.25);
check(tee.passive && tee.reciprocal && !tee.unitary);
for (const bad of [{links:[...input.links,...input.links]},
    {links:[{...input.links[0],through:[1.1,0]}]},
    {links:[{...input.links[0],channels:['a','x']}]},
    {components:[{...input.components[0],wavelength_nm:900},input.components[1]]}]) {
  let failed=false;
  try { circuit({...input,...bad}); } catch { failed=true; }
  check(failed);
}

// A quadrature hybrid feeding two matched terminations. Equal input
// powers excite opposite loads when the relative phase changes sign.
// One arm loses half its power before reaching its load.
const u=Math.SQRT1_2,t=[u,0],c=[0,u];
const hybrid={wavelength_nm:1000,power_operators:true,components:[
  {source:'synthetic hybrid',channels:['x','y','a','b'],reference_planes_nm:[0,0,0,0],
    S:[[z,z,t,c],[z,z,c,t],[t,c,z,z],[c,t,z,z]]},
  {source:'load A',channels:['A'],reference_planes_nm:[1],S:[[z]]},
  {source:'load B',channels:['B'],reference_planes_nm:[1],S:[[z]]}],
  links:[{source:'3 dB arm',channels:['a','A'],through:t},
         {source:'ideal arm',channels:['b','B'],through:o}]};
const op=circuit(hybrid).power_operators;
const armA=[[[.25,0],[0,.25]],[[0,-.25],[.25,0]]];
compare(op.component_deficits[1],armA);
compare(op.link_losses[0],armA);
compare(op.component_deficits[2],[[[.5,0],[0,-.5]],[[0,.5],[.5,0]]]);
compare(op.external_deficit,[[o,z],[z,o]]);
near(op.balance_error_inf,0);
check(!('power_operators' in result));

function contract(M,drive) {
  // Evaluate real and imaginary parts directly in the supplied basis.
  let re=0,im=0;
  M.forEach((row,i)=>row.forEach(([a,b],j)=>{
    const [x,y]=drive[i],[h,k]=drive[j];
    re+=a*(x*h+y*k)-b*(x*k-y*h);
    im+=a*(x*k-y*h)+b*(x*h+y*k);
  }));
  near(im,0);
  return re;
}
for (const sign of [-1,1]) {
  const drive=[t,[0,sign*u]];
  const q=circuit({...hybrid,incident:drive,power_operators:false});
  compare(q.component_deficits_W_m,sign===1?[0,0,1]:[0,.5,0]);
  compare(op.component_deficits.map(M=>contract(M,drive)),q.component_deficits_W_m);
  compare(op.link_losses.map(M=>contract(M,drive)),q.link_losses_W_m);
}

const feedback=joined.power_operators;
near(feedback.balance_error_inf,0);
near(contract(feedback.link_losses[1],incident),cascade.missing_W_m);
near(contract(feedback.external_deficit,incident),cascade.missing_W_m);

// Known equal-power mixture. 80% y=i*x and 20% y=-i*x gives
// C_xy=-0.30i. Both uncertain endpoints are physically attainable.
function evidence(im=-.3,error=.01) {
  return {source:'synthetic quadrature mixture',kind:'synthetic',
    wavelength_nm:1000,channels:['x','y'],reference_planes_nm:[0,0],
    C_W_m:[[[.5,0],[0,im]],[[0,-im],[.5,0]]],
    absolute_error_W_m:[[0,error],[error,0]]};
}
function mixture(im,error) {
  return circuit({...hybrid,incident_coherence:evidence(im,error),power_operators:false});
}
const mixed=mixture(-.3,.01);
check(!('incident' in mixed)&&!('internal' in mixed)&&mixed.ensemble.numerical_rank===2);
const avg=mixed.ensemble;
near(avg.incident.value_W_m,1);
near(avg.external_deficit.value_W_m,1);
near(avg.balance_error_W_m,0);
compare(avg.component_deficits.map(r=>r.value_W_m),[0,.1,.8]);
compare(avg.link_losses.map(r=>r.value_W_m),[.1,0]);
compare(avg.component_deficits[2].range_W_m,[.79,.81]);
check(avg.component_deficits[2].range_W_m[1]<.85&&avg.evidence.kind==='synthetic');
const broad=mixture(-.3,.1).ensemble.component_deficits[2];
compare(broad.range_W_m,[.7,.9]);
check(broad.range_W_m[1]>.85);
near(mixture(.3,0).ensemble.component_deficits[2].value_W_m,.2);
check(mixture(-.5,0).ensemble.numerical_rank===1);
compare(mixture(-.5,.2).ensemble.component_deficits[2].range_W_m,[.8,1]);

// A rank-one coherence must reproduce an independent coherent cascade
// including both outgoing ports and feedback losses.
const rankOne={...evidence(),channels:joined.channels,reference_planes_nm:joined.reference_planes_nm,
  C_W_m:incident.map(([a,b])=>incident.map(([x,y])=>[a*x+b*y,b*x-a*y])),
  absolute_error_W_m:[[0,0],[0,0]]};
const stats=circuit({...input,components:sections,links:joined.links,incident_coherence:rankOne}).ensemble;
near(stats.link_losses[1].value_W_m,cascade.missing_W_m);
compare(stats.outgoing.map(r=>r.value_W_m),cascade.outgoing.map(([x,y])=>x*x+y*y));
near(stats.balance_error_W_m,0);
function reject(request) {
  let failed=false;
  try { circuit(request); } catch { failed=true; }
  check(failed);
}
for (const bad of [{channels:['y','x']},{reference_planes_nm:[0,1]},{wavelength_nm:999},
    {source:''},{kind:'unknown'},{absolute_error_W_m:[[0,.01],[0,0]]},
    {absolute_error_W_m:[[0,0],[0,-1]]},{C_W_m:[[o,z],[o,o]]},
    {C_W_m:[[o,z],[z,[-1,0]]]},{C_W_m:[[o,o],[o,z]]},evidence(.5001,.2)]) {
  reject({...hybrid,incident_coherence:{...evidence(),...bad}});
}
reject({...hybrid,incident:[o,o],incident_coherence:evidence()});
// Three 2x2 principal minors are positive, yet one eigenvalue is -0.5.
const neg=[-.75,0];
reject({...hybrid,components:[
  {source:'junction',channels:['u','v','w','a'],reference_planes_nm:[0,0,0,0],S:junction},
  {source:'load',channels:['b'],reference_planes_nm:[0],S:[[z]]}],links:input.links,
  incident_coherence:{...evidence(),channels:['u','v','w'],reference_planes_nm:[0,0,0],
    C_W_m:[[o,neg,neg],[neg,o,neg],[neg,neg,o]],absolute_error_W_m:Array(3).fill([0,0,0])}});

// Four matched outputs measure |x±y|²/4 and |x±i y|²/4.
// Each nominal input power is 0.45 with hard uncertainty 0.05.
// A 0.45 monitor on the first port forces Re C01=0.9-(P+Q)/2.
const half=[.5,0],minus=[-.5,0],aI=[0,.5],bI=[0,-.5];
const coeff=[half,minus,aI,bI];
const quad={wavelength_nm:1000,components:[
  {source:'synthetic four-arm analyzer',channels:['x','y','a','b','c','d'],
    reference_planes_nm:Array(6).fill(0),S:[
      [z,z,half,half,half,half],[z,z,...coeff],
      ...coeff.map(v=>[half,v,z,z,z,z])]},
  ...['A','B','C','D'].map(label=>({source:'matched load '+label,channels:[label],
    reference_planes_nm:[1],S:[[z]]}))],
  links:['a','b','c','d'].map(label=>({source:'ideal lead',channels:[label,label.toUpperCase()],through:o}))};
const monitor=(index,lo,hi=lo)=>({source:'synthetic matched power',quantity:'component_deficits',
  index,range_W_m:[lo,hi],saturated:false});
const evidenceBox={...evidence(0,.5),C_W_m:[[[.45,0],z],[z,[.45,0]]],
  absolute_error_W_m:[[.05,.5],[.5,.05]]};
function predict(...monitors) {
  return circuit({...quad,incident_coherence:{...evidenceBox,monitors}}).ensemble.conditioned;
}
const observed=predict(monitor(1,.45));
check(observed.status==='outer_only');
const third=observed.component_deficits[3];
near(third.range_W_m[0],.1,1e-8);
near(third.range_W_m[1],.4,1e-8);
near(third.positive.weights[0],-4/3,1e-4);
// Both endpoints are realized with P=Q=.5 and C01=.4±.3i.
for(const sign of [-1,1]) {
  const actual=circuit({...quad,incident:[[u,0],[.8*u,-sign*.6*u]]});
  near(actual.component_deficits_W_m[1],.45);
  near(actual.component_deficits_W_m[3],.25+sign*.15);
}
const wide=predict(monitor(1,.40,.46));
near(wide.component_deficits[3].range_W_m[1],.45,1e-8);
const second=predict(monitor(1,.45),monitor(3,.4));
check(second.status==='outer_only');
for(const endpoint of second.component_deficits[4].range_W_m) near(endpoint,.1,1e-8);
check(predict(monitor(1,.45),monitor(3,.45)).status==='inconsistent_or_numerical_failure');
check(predict({...monitor(1,.45),saturated:true}).status==='unresolved');
check(predict({...monitor(1,.45),quantity:'link_losses'}).status==='inconsistent_or_numerical_failure');
for (const bad of [{index:99},{range_W_m:[.5,.3]},{source:''},{quantity:'unknown'}])
  reject({...quad,incident_coherence:{...evidenceBox,monitors:[{...monitor(1,.45),...bad}]}});

// An ideal splice swaps the two drives. The output monitor limits
// only the second power and thus the available total input power.
const splice=circuit({...input,incident_coherence:{...evidenceBox,channels:result.channels,
  reference_planes_nm:result.reference_planes_nm,
  monitors:[{...monitor(0,.42,.43),quantity:'outgoing'}]}}).ensemble.conditioned;
check(splice.status==='outer_only');
near(splice.incident.range_W_m[0],.82,1e-8);
near(splice.incident.range_W_m[1],.93,1e-8);

// Blind frequency checks against a 1 ps delay, closed through the
// bus coupler. The analytic transfer is (t-z)/(1-t*z), t=0.8.
const nm=f=>299792.458/f;
const delayed=f=>[.8*Math.cos(2*Math.PI*(f-300)),.8*Math.sin(2*Math.PI*(f-300))];
function spectral(delta,f=300,error=0) {
  const link={source:'synthetic 1 ps feedback',channels:['a','b'],through_table:{
    kind:'synthetic',bound_source:'analytic pure delay',curvature_per_THz2:.8*(2*Math.PI)**2,
    samples:[300+delta,300-delta].map(nu=>({wavelength_nm:nm(nu),through:delayed(nu),absolute_error:error}))}};
  const t=[.8,0],c=[0,.6];
  return {wavelength_nm:nm(f),components:[
    {source:'synthetic coupler',channels:['L','a','R','b'],reference_planes_nm:[0,0,0,0],
      S:[[z,z,t,c],[z,z,c,t],[t,c,z,z],[c,t,z,z]]}],links:[link]};
}
function truth(f) {
  const [x,y]=delayed(f),d=(1-.8*x)**2+(.8*y)**2;
  return [((.8-x)*(1-.8*x)+.8*y*y)/d,-.36*y/d];
}
for (const f of [300,300.017,299.971]) {
  const q=circuit(spectral(.05,f)),bounds=q.link_uncertainty;
  check(q.passive&&bounds.status==='bounded'&&bounds.passivity_bound_met);
  const actual=truth(f);
  const err=Math.hypot(...q.S[1][0].map((x,j)=>x-actual[j]));
  check(err>.02&&err<=bounds.entry_bounds[1][0]);
  check(Math.hypot(...actual)**2<=bounds.power_gain_upper);
}
const fine=circuit(spectral(.01)),nominal=circuit(spectral(.05));
check(fine.link_uncertainty.frobenius_bound<nominal.link_uncertainty.frobenius_bound/10);
const node=circuit(spectral(.05,300.05,.001));
near(node.links[0].interpolation.radius,.001);
compare(node.S[1][0],truth(300.05));
const hidden=circuit(spectral(.5));
check(hidden.passive&&hidden.S[1][0][0]>.97&&hidden.link_uncertainty.status==='unresolved');
near(truth(300)[0],0);
reject(spectral(.05,300.1));
const badTable=spectral(.05);
badTable.links[0].through_table.samples[1].through=[1.01,0];
reject(badTable);

const mixedSpectral=spectral(.05);
reject({...mixedSpectral,incident_coherence:{...evidenceBox,channels:['L','R'],monitors:[monitor(0,0)]}});
// A matched through splice has no feedback. A synthetic calibration
// error at a table node passes directly to the other external port.
const spliceTable={...input,links:[{source:'synthetic splice',channels:['a','b'],through_table:{
  kind:'synthetic',curvature_per_THz2:0,bound_source:'constant attenuation',
  samples:[900,1000].map(w=>({wavelength_nm:w,absolute_error:.01,through:[.99,0]}))}}]};
const exactLink=circuit(spliceTable);
near(exactLink.link_uncertainty.feedback_factor,0);
near(exactLink.link_uncertainty.entry_bounds[1][0],.01);
check(!exactLink.link_uncertainty.passivity_bound_met&&exactLink.passive);

// The independently summed circulating field is 0.6i/(1-0.8z).
// Check held-out internal and returning powers, including reverse drive.
function contains(interval,x) {
  check(interval[0]<=x+1e-11&&x<=interval[1]+1e-11);
}
for (const f of [300,300.017,299.971]) {
  const [x,y]=delayed(f);
  const build=.36/((1-.8*x)**2+(.8*y)**2);
  for (const direction of [0,1]) {
    const incident=direction?[z,o]:[o,z];
    const q=circuit({...spectral(.05,f),incident});
    const ranges=q.link_uncertainty.power_ranges;
    contains(ranges.internal[1-direction].outgoing_W_m,build);
    contains(ranges.internal[direction].incident_W_m,.64*build);
    contains(ranges.link_losses_W_m[0],.36*build);
    check(ranges.internal[direction].outgoing_W_m[1]<1e-20);
  }
}
const coarsePower=nominal.link_uncertainty.power_ranges.internal[1].outgoing_W_m;
const finePower=fine.link_uncertainty.power_ranges.internal[1].outgoing_W_m;
check(nominal.internal[1].outgoing_W_m<2.5&&coarsePower[0]<2.5&&coarsePower[1]>2.5);
check(finePower[0]>2.5&&finePower[1]-finePower[0]<.04);
contains(finePower,25/9);
check(!hidden.link_uncertainty.power_ranges);
compare(exactLink.link_uncertainty.power_ranges.internal[1].incident_W_m,[.98**2,1]);
compare(exactLink.link_uncertainty.power_ranges.link_losses_W_m[0],[0,1-.98**2]);

// Two uncorrelated counterpropagating drives with bounded powers.
// Swapping channel order or confusing incoming and outgoing fails.
const ensembleRing=circuit({...spectral(.01),incident_coherence:{
  ...evidence(0,0),channels:['L','R'],wavelength_nm:nm(300),
  C_W_m:[[[.75,0],z],[z,[.25,0]]],absolute_error_W_m:[[.01,0],[0,.02]]}});
const arms=ensembleRing.link_uncertainty.power_ranges;
check(arms.mode==='ensemble');
for (const P of [.74,.76]) for (const Q of [.23,.27]) {
  contains(arms.internal[1].outgoing_W_m,P*25/9);
  contains(arms.internal[0].outgoing_W_m,Q*25/9);
  contains(arms.internal[1].incident_W_m,Q*16/9);
  contains(arms.link_losses_W_m[0],P+Q);
}

// Two different link radii in a reflective cascade. Evaluate an
// independent point on each calibration disk simultaneously.
const pair=joined.links.map(({channels,source,through},i)=>({channels,source,through_table:{
  kind:'synthetic',curvature_per_THz2:0,bound_source:'constant',
  samples:[950,1050].map(w=>({wavelength_nm:w,through:through.map(v=>v*.92),
    absolute_error:i ? .045 : .012}))}}));
const requestPair={...input,components:sections,incident};
const ranges=circuit({...requestPair,links:pair}).link_uncertainty.power_ranges;
const shifted=circuit({...requestPair,links:pair.map(({channels,source,through_table},i)=>{
  const {through:[x,y],absolute_error:e}=through_table.samples[0];
  return {channels,source,through:i?[x,y-e]:[x+e,y]};
})});
shifted.internal.forEach((v,i)=>{
  contains(ranges.internal[i].incident_W_m,v.incident_W_m);
  contains(ranges.internal[i].outgoing_W_m,v.outgoing_W_m);
});
shifted.link_losses_W_m.forEach((x,i)=>contains(ranges.link_losses_W_m[i],x));

// A two-mirror cavity before a lossless quadrature splitter.
// The common uncertain spacer has no differential phase and cannot
// populate the orthogonal output, even on a feedback resonance.
const unitMode={source:'synthetic matched analyzer',channels:['X','Y'],
  reference_planes_nm:[3,3],mode:[t,c]};
const cavity={wavelength_nm:1000,readout:unitMode,components:[
  {source:'front',channels:['L','a'],reference_planes_nm:[0,0],S:mirror},
  {source:'rear',channels:['b','d'],reference_planes_nm:[1,1],S:mirror},
  {source:'splitter',channels:['e','idle','X','Y'],reference_planes_nm:[2,2,3,3],
    S:hybrid.components[0].S}],
  links:[{source:'calibrated gap',channels:['a','b'],through_table:{
    kind:'synthetic',bound_source:'constant transfer',
    samples:[900,1100].map(w=>({wavelength_nm:w,through:[.9,0],absolute_error:.03})),
    curvature_per_THz2:0}},{source:'splice',channels:['d','e'],through:o}]};
const received=circuit(cavity);
const analyzed=received.readout;
const transmit=x=>-.64*x/(1-.36*x*x);
const reflected=x=>.6-.384*x*x/(1-.36*x*x);
near(analyzed.selected.nominal.amplitude[0],transmit(.9));
near(received.outgoing[0][0],reflected(.9));
near(received.link_losses_W_m[0],1-transmit(.9)**2-reflected(.9)**2);
check(received.link_uncertainty.entry_bounds[2][0]>.04);
compare(analyzed.rejected.range_W_m,[0,0]);
for (const x of [.87,.93]) contains(analyzed.selected.range_W_m,transmit(x)**2);

// A differential reference phase rotates received power into the
// rejected channel. It changes neither reflection nor gap dissipation.
const theta=.6;
const rotated=circuit({...cavity,readout:{...unitMode,
  mode:[t,[-u*Math.sin(theta),u*Math.cos(theta)]]}});
near(rotated.readout.rejected.nominal.value_W_m,transmit(.9)**2*Math.sin(theta/2)**2);
near(rotated.readout.selected.nominal.value_W_m,transmit(.9)**2*Math.cos(theta/2)**2);
compare(rotated.link_losses_W_m,received.link_losses_W_m);
for (const x of [.87,.93]) contains(rotated.readout.rejected.range_W_m,
  transmit(x)**2*Math.sin(theta/2)**2);

// Incoherent light entering the spare port is routed to the rejected
// channel at unit power even with an uncertain upstream cavity.
const diag=[.8,.2,0,0];
const unpolarized=circuit({...cavity,incident_coherence:{kind:'synthetic',
  source:'independent left and spare inputs',wavelength_nm:1000,
  channels:received.channels,reference_planes_nm:received.reference_planes_nm,
  C_W_m:diag.map((x,i)=>diag.map((_,j)=>[i===j?x:0,0])),
  absolute_error_W_m:diag.map(()=>diag.map(()=>0))}});
compare(unpolarized.readout.rejected.range_W_m,[.2,.2]);
near(unpolarized.readout.selected.nominal.value_W_m,.8*transmit(.9)**2);
const unknown=circuit({...spectral(.5),readout:{...unitMode,channels:['L','R'],reference_planes_nm:[0,0]}});
check(unknown.readout.selected.status==='unresolved'&&unknown.readout.selected.range_W_m===null);
for (const bad of [{channels:['X','X']},{channels:['a','Y']},{mode:[o,o]},
    {reference_planes_nm:[1,3]},{source:''}]) reject({...cavity,readout:{...unitMode,...bad}});

// Fixed synthetic spacer. A single phase calibration shifts both
// complementary outputs and leaves the upstream pair energy unchanged.
const fixedCavity={...cavity,links:[{source:'known gap',channels:['a','b'],through:[.9,0]},cavity.links[1]]};
function calibrated(request,lo,hi) {
  return circuit({...request,readout:{...request.readout,
    phase_calibration:{source:'synthetic hard offset',offset_rad:[lo,hi]}}}).readout;
}
const narrow=calibrated(cavity,-.1,.1),broadCal=calibrated(cavity,-.3,.3);
const wrapped=calibrated(fixedCavity,5.9,6.5);
const total=transmit(.9)**2;
check(narrow.rejected.range_W_m[1]<.01&&broadCal.rejected.range_W_m[1]>.01);
check(broadCal.rejected.range_W_m[0]===0&&total*Math.sin(.15)**2>.01);
compare(narrow.pair_power.range_W_m,broadCal.pair_power.range_W_m);
near(narrow.balance_error_W_m,0);
near(wrapped.rejected.nominal_phase_extrema[0].offset_rad,2*Math.PI);
check(wrapped.rejected.range_W_m[0]===0);
near(wrapped.rejected.range_W_m[1],total*Math.sin(5.9/2)**2);
const interior=calibrated(fixedCavity,2.8,3.3);
near(interior.rejected.nominal_phase_extrema[1].offset_rad,Math.PI);
near(interior.rejected.range_W_m[1],total);
near(interior.selected.range_W_m[1]+interior.rejected.range_W_m[0],total);
for(const x of [.87,.9,.93]) for(const d of [-.3,-.11,.23,.3]) {
  const leakage=transmit(x)**2*Math.sin(d/2)**2;
  contains(broadCal.rejected.range_W_m,leakage);
  contains(broadCal.selected.range_W_m,transmit(x)**2-leakage);
  contains(broadCal.pair_power.range_W_m,transmit(x)**2);
}
// A baseline offset of +0.6 and calibration offsets of -0.7 to -0.4
// include a dark state. Reversing the offset sign would miss it.
const shiftedAnalyzer={...fixedCavity,readout:rotated.readout.evidence};
const corrected=calibrated(shiftedAnalyzer,-.7,-.4);
near(corrected.rejected.nominal_phase_extrema[0].offset_rad,-.6);
near(corrected.rejected.range_W_m[1],total*Math.sin(.1)**2);
// Identity splice swaps its two inputs. The analyzer sums the outputs.
// For C01=-0.3i, C_out,01=+0.3i, so selected power is 0.5-0.3 sin d.
const mixedAnalyzer={...input,incident_coherence:{...evidence(-.3,.01),channels:result.channels,
  reference_planes_nm:result.reference_planes_nm},
  readout:{...unitMode,channels:result.channels,reference_planes_nm:result.reference_planes_nm,mode:[t,t]}};
const statCal=calibrated(mixedAnalyzer,1,2);
near(statCal.selected.nominal_phase_extrema[0].offset_rad,Math.PI/2);
near(statCal.selected.nominal_phase_extrema[0].value_W_m,.2);
near(statCal.selected.range_W_m[0],.19);
near(statCal.rejected.range_W_m[1],.81);
compare(statCal.pair_power.range_W_m,[1,1]);
const notBounded=calibrated({...spectral(.5),readout:unknown.readout.evidence},-.1,.1);
check(notBounded.rejected.range_W_m===null&&notBounded.pair_power.range_W_m===null);
for (const invalid of [[1,-1],[1],[0,Infinity]]) reject({...cavity,readout:{...unitMode,
  phase_calibration:{source:'synthetic',offset_rad:invalid}}});

// A balanced quadrature splitter sends the second polarization
// through an extra 1 ps delay. Each center drive carries bin power.
function bandBin(f,width,power,delay=1) {
  const phase=2*Math.PI*(f-300)*delay;
  return {source:'synthetic flat bin',width_THz:width,differential_delay_ps:delay,profile_error_W_m:0,
    center:{wavelength_nm:nm(f),incident:[[Math.sqrt(power),0],z,z,z],
      components:[{...hybrid.components[0],channels:['source','unused','X','a']},
        {...input.components[1],channels:['b','Y']}],
      links:[{source:'synthetic delay',channels:['a','b'],through:[Math.cos(phase),Math.sin(phase)]}],
      readout:{...unitMode,reference_planes_nm:[0,3]}}};
}
function spectrum(bins,offset_rad=[0,0]) {
  return circuit({band_readout:{bins,source:'synthetic two-polarization receiver',
    phase_calibration:{source:'shared analyzer',offset_rad}}});
}
const bin=bandBin(300,1.5,1);
const redBand=spectrum([bin]);
// Independent integral of cos²(pi*(f-300)) from 299.25 to 300.75 THz.
const meanBand=.5-1/(3*Math.PI);
near(redBand.selected.range_W_m[0],meanBand);
near(redBand.rejected.range_W_m[1],1-meanBand);
near(redBand.balance_error_W_m,0);
near(spectrum([bandBin(300,0,1)]).selected.range_W_m[0],1);
const splitBand=spectrum([-.5625,-.1875,.1875,.5625].map(x=>bandBin(300+x,.375,.25)));
compare(splitBand.selected.range_W_m,redBand.selected.range_W_m);
// Two equal lines differ by half a cycle. Each by itself can go
// dark, but a shared static phase cannot extinguish both lines.
const lines=[bandBin(300,0,.5),bandBin(300.5,0,.5)];
const balanced=spectrum(lines,[0,2*Math.PI]);
compare(balanced.selected.range_W_m,[.5,.5]);
compare(balanced.rejected.range_W_m,[.5,.5]);
near(balanced.nominal_pair_W_m,1);
const offCenter=spectrum([bandBin(300.25,.5,1)],[0,2]);
near(offCenter.selected.nominal_phase_extrema[1].offset_rad,Math.PI/2);
near(offCenter.selected.nominal_phase_extrema[1].value_W_m,.5+1/Math.PI);
const uncertainBin=spectrum([{...bin,profile_error_W_m:.02}]);
compare(uncertainBin.selected.range_W_m,[meanBand-.02,meanBand+.02]);
for (const bins of [[bin,bin],[bin,bandBin(301,1,1)],[{...bin,profile_error_W_m:-1}],
    [{...bin,center:{...bin.center,incident:undefined}}]]) {
  reject({band_readout:{bins,source:'bad',phase_calibration:{source:'test',offset_rad:[0,0]}}});
}

// A failed contraction at just one center invalidates the band.
const blocked=spectrum([{...bin,width_THz:0,center:{...spectral(.5),incident:[o,z],
  readout:unknown.readout.evidence}}]);
check(blocked.status==='unresolved'&&blocked.failed_bin===0);
// At the fixed cavity with independent left and spare illuminations,
// integration over a whole fringe divides their combined power equally.
const mixedBin={...bin,width_THz:1,center:{...fixedCavity,
  incident_coherence:unpolarized.ensemble.evidence}};
const integrated=spectrum([mixedBin]);
near(integrated.selected.range_W_m[1],(.8*total+.2)/2);
near(integrated.rejected.range_W_m[0],(.8*total+.2)/2);
