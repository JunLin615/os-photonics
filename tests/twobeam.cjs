'use strict'
const solve=require('../os_photonics/twobeam.cjs')
const input=require('../os_photonics/examples.cjs').twobeam
function close(a,b,scale) {
  if (!(Math.abs(a-b)<1e-10*scale)) throw Error('two beam mismatch '+a+' vs '+b)
}
for (const polarization of ['TE','TM']) {
  const params={...input,device:{...input.device,polarization}}
  const a=solve(params)
  const b=solve({...params,beams:params.beams.slice().reverse(),phase_rad:-params.phase_rad})
  a.power_W.forEach((w,i)=>close(w,b.power_W[i],a.mean_W))
  close(solve({...params,phase_rad:a.maximum_phase_rad}).total_W,a.max_W,a.mean_W)
  close(solve({...params,coherence:0}).total_W,a.mean_W,a.mean_W)
  const same={...params,beams:[input.beams[0],input.beams[0]],coherence:1}
  close(solve({...same,phase_rad:0}).total_W,4*a.separate_W[0],a.mean_W)
  close(solve({...same,phase_rad:Math.PI}).total_W,0,a.mean_W)
}
// Opposing waves in the weak-contrast limit. At z=+15 nm the
// relative phase at the absorber is phi - 2 k z for Ey.
const weak=solve({...input,device:{...input.device,polarization:'TE',indices:[[1],[[1,1e-6]]]},
  beams:input.beams.map((b,i)=>({...b,angle_deg:180*i})),coherence:1})
const expected=1+Math.cos(input.phase_rad-2*Math.PI*30/532)
if (Math.abs(weak.total_W/weak.mean_W-expected)>1e-5) throw Error('phase sign')
