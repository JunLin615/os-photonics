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
const joined=circuit({...input,components:sections,incident,links:[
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
