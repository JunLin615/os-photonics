'use strict'
const solve=require('../os_photonics/crossedgap.cjs')
const circuit=require('../os_photonics/circuit.cjs')
function check(ok,name) { if (!ok) throw Error(name) }
function near(a,b,t=1e-9) { check(Math.abs(a-b)<t,'expected '+b+', got '+a) }
const device={wavelength_nm:600,period_nm:480,layers:[
  {indices:[[2,1],[1,1]],thickness_nm:70},{indices:[[1,2],[1,1]],thickness_nm:70}]}
const incident=[{side:'front',m:0,n:0,polarization:'p',amplitude_sqrt_W:[1e-5,0]}]
const input={source:'synthetic',device,incident,gap_nm:50,gap_n:1,atol:.001}
const short=solve(input),far=solve({...input,gap_nm:1200})
const edge=solve({...input,gap_nm:1200,device:{...device,period_nm:595}})
check(short.status==='unresolved' && short.error_frobenius>.15,'short gap')
check(far.status==='within_tolerance' && far.error_frobenius<2e-5,'far gap')
check(edge.status==='unresolved' && edge.error_frobenius>.8,'near cutoff')
near(far.slowest.length_nm,600/(2*Math.PI*.75))
near(edge.slowest.amplitude,Math.exp(-1200*2*Math.PI*Math.sqrt(1/595**2-1/600**2)))
for (const r of [short,far,edge]) {
  near(r.reference_planes_nm[1],140+r.gap_nm)
  near(r.deficit_W/r.incident_W,0)
  near(r.reference_deficit_W/r.incident_W,0)
  check(r.output_error_sqrt_W<=r.incident_bound_sqrt_W,'Frobenius bound')
}

// Analytic control. Uniform glass transmits every mode through all three
// regions with the correct phase even for a subwavelength separation.
const slab={wavelength_nm:600,period_nm:310,incident_n:1.4,substrate_n:1.4,angle_deg:12,
  layers:[{indices:[[1.4]],thickness_nm:50},{indices:[[1.4]],thickness_nm:72}]}
const uniform=solve({...input,device:slab,gap_n:1.4,gap_nm:8})
const phase=2*Math.PI*1.4*Math.cos(12*Math.PI/180)*130/600
near(uniform.error_frobenius,0)
near(uniform.outgoing[2][0]/1e-5,Math.cos(phase))
near(uniform.outgoing[2][1]/1e-5,Math.sin(phase))

// Six internal channels. Reproduce the result from the circuit input
// alone, explicitly converting per-meter amplitudes to per-cell units.
const multi=solve({...input,gap_nm:1500,gap_n:1.2,
  device:{...device,period_nm:720,period_y_nm:420,substrate_n:1.15,angle_deg:4,azimuth_deg:12},
  incident:[...incident,{side:'rear',m:-1,n:0,polarization:'s',amplitude_sqrt_W:[0,2e-5]}]})
check(multi.status==='within_tolerance' && multi.circuit_input.links.length===6,'all gap modes')
const replay=circuit(multi.circuit_input)
replay.outgoing.forEach((z,i)=>z.forEach((x,j)=>{
  near(x*Math.sqrt(420e-9)*multi.circuit_to_ports_sign[i],multi.outgoing[i][j],1e-16)
}))
near(multi.incident_W/1e-10,5)
for (const invalid of [{gap_nm:0},{atol:-1},{device:{...device,layers:[device.layers[0]]}},
  {device:{...device,angle_deg:41},gap_n:.5}]) {
  let fail=false
  try { solve({...input,...invalid}) } catch(e) { fail=e instanceof RangeError }
  check(fail,'invalid geometry or tolerance')
}

// Analytic uniform-gap propagation with a selectable evanescent shell.
// Suppress every decaying channel to reproduce the independent circuit.
const nearCutoff={...input,device:{...device,period_nm:595},gap_nm:1200}
const absent=solve({...nearCutoff,evanescent_min:1})
const shell=solve({...nearCutoff,evanescent_min:.1})
const all=solve({...nearCutoff,evanescent_min:0})
function same(A,B) {
  A.forEach((row,i)=>row.forEach((z,j)=>z.forEach((v,k)=>near(v,B[i][j][k],1e-8))))
}
same(absent.evanescent.S,absent.S)
same(all.evanescent.S,all.reference_S)
check(all.evanescent.retained.length===8 && absent.evanescent.retained.length===0,'full and empty')
check(shell.evanescent.retained.length===4 &&
  shell.evanescent.retained.every(o=>Math.abs(o.m)+Math.abs(o.n)===1),'axial shell')
check(shell.status==='unresolved' && shell.evanescent.status==='within_tolerance' &&
  shell.evanescent.error_frobenius<5e-7,'recover slow evanescent coupling')
near(shell.evanescent.deficit_W/shell.incident_W,0)
const narrow=solve({...nearCutoff,gap_nm:50,evanescent_min:.8})
check(narrow.evanescent.retained.length===4 && narrow.evanescent.error_frobenius>.01 &&
  narrow.evanescent.status==='unresolved','same shell insufficient at small gap')

// Tilt splits the axial degeneracy. Opposite-carrier reciprocity must
// use the opposite retained set. Include loss to check passivity.
const tilted={...nearCutoff,gap_nm:300,evanescent_min:.15,device:{...device,period_nm:520,
  angle_deg:6,azimuth_deg:18,layers:[{indices:[[[2,.08],1],[1,1]],thickness_nm:70},device.layers[1]]}}
const off=solve(tilted).evanescent
check(off.retained.length>0 && off.retained.length<4 && off.passive && off.deficit_W>0 &&
  off.reciprocity_error<1e-8,'tilted passive partial shell')
const offEmpty=solve({...tilted,evanescent_min:1})
same(offEmpty.evanescent.S,offEmpty.S)
