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

// One output reduces the Hermitian difference to two rank-one terms.
// Its nonzero eigenvalues follow from trace and determinant, independent
// of the multiport singular-value calculation.
{
  const x={...nearCutoff,gap_nm:50}
  const outputs=[{side:'rear',m:0,n:0,polarization:'s'}]
  const select={outputs,metric:'power',tolerance:.005}
  const y=solve({...x,select})
  const a=y.selection
  const b=solve({...x,select:{...select,metric:'amplitude'}}).selection
  const total=solve({...x,select:{metric:'power',tolerance:.005}}).selection
  check(a.chosen.retained.length===4 && b.chosen.retained.length===8 &&
    total.chosen.retained.length===0,'objective-dependent cutoffs')
  const row=a.output_indices[0]
  check(y.ports[row].side==='rear' && y.ports[row].polarization==='s','projected row')
  const A=y.reference_S[row]
  const norm2=v=>v.reduce((s,[re,im])=>s+re*re+im*im,0)
  function power(v,w) {
    let re=0,im=0
    v.forEach(([r,i],j)=>{
      re+=r*w[j][0]-i*w[j][1]
      im+=r*w[j][1]+i*w[j][0]
    })
    return re*re+im*im
  }
  for (const [i,M] of [y.S,a.chosen.S].entries()) {
    const B=M[row],aa=norm2(A),bb=norm2(B)
    const amplitude=Math.sqrt(norm2(B.map(([r,t],j)=>[r-A[j][0],t-A[j][1]])))
    const overlap=power(A.map(([r,t])=>[r,-t]),B)
    const worst=(Math.abs(aa-bb)+Math.sqrt(Math.max(0,(aa+bb)**2-4*overlap)))/2
    near(a.trials[i].worst,worst,1e-8)
    near(b.trials[i].worst,amplitude,1e-8)
    const w=a.trials[i].witness
    near(norm2(w),1)
    near(Math.abs(power(A,w)-power(B,w)),worst,1e-8)
  }
  const limited=solve({...x,select:{...select,max_trials:1}}).selection
  check(limited.chosen===null && limited.status==='unresolved' &&
    limited.reason==='trial_budget','unverified prefixes cannot pass')
  for (const bad of [{outputs:outputs.concat(outputs)},{metric:'relative'},{output:outputs}]) {
    let failed=false
    try { solve({...x,select:{...select,...bad}}) } catch(e) { failed=e instanceof RangeError }
    check(failed,'invalid selection')
  }
}

// Compare against incoherent sums of coherent fields at opposite phases.
// The |mu|=1 case is a single deterministic illumination.
{
  const label=side=>({side,m:0,n:0,polarization:'s'})
  const pair={inputs:['front','rear'].map(side=>({...label(side),power_W:5e-4})),
    coherence:[0,0]}
  const select={metric:'pair_power',outputs:[label('rear')],pair,tolerance:.005}
  const run=changes=>solve({...nearCutoff,incident:[],gap_nm:50,
    select:{...select,pair:{...pair,...changes}}}).selection
  const dark=run({})
  const unknown=run({radius:1})
  check(dark.chosen.retained.length===0 && unknown.chosen.retained.length===4,
    'coherence uncertainty changes required orders')
  near(dark.pair.reference.nominal_W,5e-4,1e-14)
  near(unknown.trials[0].worst_W,4.74007342e-4,1e-10)
  near(unknown.trials[1].worst_W,3.49999123e-6,1e-11)
  const inputs=pair.inputs.map((item,i)=>({...item,power_W:i?7e-4:3e-4}))
  const coherence=[.3,-.4],radius=.35
  const y=run({inputs,coherence,radius})
  const [a,b]=y.pair.input_indices,[j]=y.output_indices
  const mix=(M,[u,v])=>{
    const mag=Math.hypot(u,v),phi=Math.atan2(v,u)
    const [x,z]=M[j][a],[r,t]=M[j][b]
    function intensity(angle) {
      const c=Math.cos(angle),s=Math.sin(angle)
      return (Math.sqrt(.0003)*x+Math.sqrt(.0007)*(r*c-t*s))**2+
        (Math.sqrt(.0003)*z+Math.sqrt(.0007)*(r*s+t*c))**2
    }
    return .5*((1+mag)*intensity(phi)+(1-mag)*intensity(phi+Math.PI))
  }
  near(y.pair.reference.nominal_W,mix(narrow.reference_S,coherence),1e-13)
  for (const [i,M] of [narrow.S,narrow.evanescent.S].entries()) {
    const trial=y.trials[i],mu=trial.worst_coherence
    near(Math.hypot(mu[0]-.3,mu[1]+.4),radius)
    near(trial.candidate.nominal_W,mix(M,coherence),1e-13)
    const error=v=>Math.abs(mix(M,v)-mix(narrow.reference_S,v))
    near(error(mu),trial.worst_W,1e-13)
    let scan=0
    for (let k=0;k<512;k++) {
      const t=2*Math.PI*k/512
      scan=Math.max(scan,error([.3+radius*Math.cos(t),-.4+radius*Math.sin(t)]))
    }
    near(scan,trial.worst_W,5e-9)
  }
  for (const bad of [{radius:1.01},{coherence:[.8,.6],radius:.2},{inputs:[inputs[0],inputs[0]]}]) {
    let rejected=false
    try { run(bad) } catch(e) { rejected=e instanceof RangeError }
    check(rejected,'invalid pair statistics')
  }
}

// A common power budget can be exceeded even if each change separately
// passes. Replay the receiver fields for 512 coherent relative phases.
{
  const mode=side=>({side,m:0,n:0,polarization:'s'})
  const pair={inputs:['front','rear'].map(side=>({...mode(side),power_W:5e-4})),
    coherence:[0,0],radius:1}
  const select={metric:'pair_power',outputs:[mode('rear')],pair,
    tolerance:.004,compare_harmonics:2}
  const x={...nearCutoff,gap_nm:50,incident:[],select}
  const s=solve(x).selection
  const r=s.refinement
  check(s.status==='within_tolerance' && r.harmonic.worst<select.tolerance &&
    r.combined.worst>select.tolerance && r.status==='unresolved','joint budget')
  const [a,b]=s.pair.input_indices,[j]=s.output_indices
  function scan(M,N,powers) {
    let worst=0
    function watts(Q,t) {
      const [u,v]=Q[j][a],[w,z]=Q[j][b]
      const c=Math.cos(t),d=Math.sin(t)
      return (u*Math.sqrt(powers[0])+(w*c-z*d)*Math.sqrt(powers[1]))**2+
        (v*Math.sqrt(powers[0])+(w*d+z*c)*Math.sqrt(powers[1]))**2
    }
    for (let i=0;i<512;i++) {
      const t=2*Math.PI*i/512
      worst=Math.max(worst,Math.abs(watts(M,t)-watts(N,t)))
    }
    return worst
  }
  const equal=[5e-4,5e-4]
  near(r.harmonic.worst_W,scan(narrow.reference_S,r.reference_S,equal),1e-11)
  near(r.combined.worst_W,scan(narrow.evanescent.S,r.reference_S,equal),1e-11)
  check(r.combined.worst<=r.triangle_bound+1e-12,'triangle bound')
  const asym=solve({...x,device:{...x.device,layers:[
    {indices:[[2.6,1],[1,1]],thickness_nm:70},device.layers[1]]},
    select:{...select,tolerance:.005,pair:{...pair,
      inputs:pair.inputs.map((q,i)=>({...q,power_W:i?7e-4:3e-4}))}}})
  const refined=asym.selection.refinement
  check(asym.selection.chosen.retained.length===8 &&
    asym.selection.trials.at(-1).worst<1e-8 &&
    refined.harmonic.worst>.005 && refined.status==='unresolved','all modes insufficient')
  near(refined.harmonic.worst_W,scan(asym.reference_S,refined.reference_S,[3e-4,7e-4]),2e-10)
}

// Matched slab/gap indices, total optical thickness lambda/2 in air.
{
  const x={...nearCutoff,gap_nm:60,gap_n:1.5,device:{...nearCutoff.device,
    layers:device.layers.map(l=>({...l,indices:[[1.5]]}))},
    select:{metric:'amplitude',tolerance:1e-6,compare_harmonics:2}}
  const r=solve(x).selection.refinement
  check(r.status==='within_tolerance','uniform stack supports agree')
  r.reference_S.forEach((row,i)=>row.forEach(([re,im],j)=>{
    near(re,Math.abs(i-j)===2?-1:0)
    near(im,0)
  }))
}

// Rear launch at two distinct tilted orders. The gap and layers are air,
// so only the rear dielectric interface reflects. Check tangential p sign,
// s phase, power-wave transmission and leakage into all other open orders.
{
  const inputs=[{side:'rear',m:0,n:0,polarization:'s',power_W:.0005},
    {side:'rear',m:-1,n:0,polarization:'p',power_W:.0005}]
  const mode={outward_nm:170,center_nm:[111,37],
    exposure:{duration_s:.001,velocity_nm_s:[1080000,300000]},coefficients:[
    {m:0,n:0,jones:[[Math.SQRT1_2,0],[0,0]]},{m:-1,n:0,jones:[[0,.5],[.5,0]]}]}
  const analyzer={axis:[0,0,-1],na:.8,lab_axis:[Math.SQRT1_2,Math.SQRT1_2,0],pass:.9,reject:.03,mode}
  const select={metric:'pair_power',tolerance:1e-6,compare_harmonics:2,
    domain:{wavelength_nm:[390,630],angle_deg:[0,12]},
    pair:{inputs,coherence:[0,0],radius:1},analyzer}
  const y=solve({...input,incident:[],select,gap_nm:10,device:{...device,
    period_nm:720,period_y_nm:420,angle_deg:4,azimuth_deg:12,substrate_n:1.15,
    layers:device.layers.map(l=>({...l,indices:[[1]]}))}})
  const r=y.selection.refinement
  const {columns,max_power_gain,evaluations}=r.reference_columns
  check(evaluations===1 && columns.length===12 && r.status==='within_tolerance',
    'pair-only refinement')
  near(max_power_gain,1)
  check(y.selection.domain.issues.some(o=>o.m===-2 && o.n===0 && o.side==='front' &&
    o.reason==='outside_basis'),'missing orders at the blue end')
  const filtered=y.selection.analyzer.orders
  check(filtered.length===3 && filtered.every(o=>o.accepted===(o.m<=0)),'NA blocks +1')
  let expected=0
  const coupling=[]
  inputs.forEach(({m,polarization},j)=>{
    const k=Math.sin(4*Math.PI/180),az=12*Math.PI/180
    const u=(k*Math.cos(az)+m*600/720)**2+(k*Math.sin(az))**2
    const q=Math.sqrt(1-u),v=Math.sqrt(1.15**2-u)
    const Y=(n,z)=>polarization==='s'?z:n*n/z
    const A=Y(1.15,v),B=Y(1,q)
    const t=2*Math.sqrt(A*B)/(A+B),phase=2*Math.PI*q*150/600
    // Malus law from the interface ray, independent of stored port axes.
    const X=k*Math.cos(az)+m*600/720,Yt=k*Math.sin(az)
    const proj2=1-(X+Yt)**2/2
    const ratio=(polarization==='s'?X-Yt:q*(X+Yt))**2/(2*u*proj2)
    const expectedOrder=.0005*t*t*(.03+.87*ratio)
    expected+=expectedOrder
    const order=filtered.find(o=>o.m===m)
    near(order.projection_norm,Math.sqrt(proj2))
    near(order.transverse[0]*X+order.transverse[1]*Yt-order.transverse[2]*q,0)
    near(r.pair.reference.resolved.by_order.find(o=>o.m===m).nominal_W,expectedOrder,1e-12)
    // Independent lab projections on a and k cross a. The m=-1 input
    // uses the reversed transverse order axis. Include 150 nm of air
    // inside the stack and another 170 nm to the front receiver.
    const scale=t/Math.sqrt(2*u*proj2)
    const re=m===0?scale*(X-Yt)*Math.sqrt(.9/2):-scale*(X-Yt)*Math.sqrt(.03)/2
    const im=m===0?0:scale*q*(X+Yt)*Math.sqrt(.9)/2
    const angle=2*Math.PI/600*(q*320+X*111+Yt*37)
    coupling.push([re*Math.cos(angle)-im*Math.sin(angle),im*Math.cos(angle)+re*Math.sin(angle)])
    y.ports.forEach((p,i)=>{
      const same=p.m===m && p.n===0 && p.polarization===polarization
      const reflected=p.side==='rear'
      near(columns[i][j][0],!same?0:reflected?(A-B)/(A+B):t*Math.cos(phase))
      near(columns[i][j][1],!same || reflected?0:t*Math.sin(phase))
    })
  })
  near(y.selection.pair.reference.resolved.nominal_W,expected,1e-12)
  near(r.pair.reference.resolved.nominal_W,expected,1e-12)
  near(y.selection.analyzer.mode.plane_z_nm,-170)
  const [[a,b],[c,d]]=coupling
  const avg=r.pair.reference,ref=avg.exposure.midpoint
  coupling.forEach((z,j)=>z.forEach((v,i)=>near(ref.coupling[j][i],v)))
  for (const sign of [-1,1]) {
    const power=.0005*((a-sign*d)**2+(b+sign*c)**2)
    near(.001*(ref.base-sign*ref.fringe[1]),power,1e-12)
    check(power<expected,'unit mode is a contraction')
    // Sample the moving detector directly. The +300 nm y travel
    // contributes a common phase and cancels between the two orders.
    let sampled=0
    const N=2048
    for (let j=0;j<N;j++) {
      const phase=-3*Math.PI*((j+.5)/N-.5)
      const x=c*Math.cos(phase)-d*Math.sin(phase)
      const y=c*Math.sin(phase)+d*Math.cos(phase)
      sampled+=.0005*((a-sign*y)**2+(b+sign*x)**2)/N
    }
    near(.001*(avg.base-sign*avg.fringe[1]),sampled,1e-10)
    check((power-ref.nominal_W)*(sampled-avg.nominal_W)<0,'signed exposure reversal')
  }
  near(avg.exposure.energy_J,avg.nominal_W*.001,1e-14)
  near(avg.range_W[1]-avg.range_W[0],(ref.range_W[1]-ref.range_W[0])*2/(3*Math.PI),1e-12)
  near(ref.range_W[1],.0005*(Math.hypot(a,b)+Math.hypot(c,d))**2,1e-12)
}

// A uniform front layer leaves only one translated pattern. Coherent
// input orders 0,+1 give a known fringe exp(+i G dx), including when
// the rear center crosses a cell boundary. Integrate its moments exactly.
{
  const channel=m=>({side:'front',m,n:0,polarization:'s',power_W:.0005})
  const select={metric:'pair_power',tolerance:1,
    outputs:[{side:'rear',m:0,n:0,polarization:'s'}],
    pair:{inputs:[channel(0),channel(1)],coherence:[0,.6],radius:.4},
    drift:{half_span_nm:[90,0],atol_W:1e-9}}
  const y=solve({...input,incident:[],device:{...device,period_nm:700,period_y_nm:400,
    layers:[{indices:[[1]],thickness_nm:70},{...device.layers[1],shift_x_nm:335}]},select})
  const {pair,drift}=y.selection
  const {base,fringe:[a,b]}=pair.reference
  const u=2*Math.PI*90/700,sinc=x=>Math.sin(x)/x
  const c=-.6*b,d=-.6*a
  check(Math.hypot(a,b)>.05,'resolved phase contrast')
  for (const point of drift.points) {
    const t=u*point.t
    near(point.fringe[0],a*Math.cos(t)-b*Math.sin(t))
    near(point.fringe[1],a*Math.sin(t)+b*Math.cos(t))
  }
  near(drift.mean.nominal_W,.001*(base+c*sinc(u)),1e-12)
  const variance=c*c*((1+sinc(2*u))/2-sinc(u)**2)+d*d*(1-sinc(2*u))/2
  near(drift.std_W,.001*Math.sqrt(variance),2e-12)
  near(drift.physical.worst_W,.001*(Math.abs(c)+.4*Math.hypot(a,b))*(1-sinc(u)),1e-12)
  check(drift.std_change_W>1e-9 && drift.quadrature_status==='unresolved' &&
    drift.frozen_status==='unresolved','quadrature uncertainty blocks approval')
}

// Orthogonal stripes: the moving y component runs along the rear grooves.
// Three full solves separated by 120 degrees integrate the first two
// intensity harmonics over one period independently of the sinc formula.
{
  const inputOrder=m=>({side:'front',m,n:0,polarization:'s',power_W:.0005})
  const select={metric:'pair_power',outputs:[{side:'rear',m:0,n:0,polarization:'s'}],
    tolerance:.005,pair:{inputs:[inputOrder(0),inputOrder(1)],coherence:[0,.6],radius:.4}}
  const layers=[{indices:[[1.5],[1]],thickness_nm:70},
    {indices:[[1,2]],thickness_nm:70,shift_x_nm:335}]
  const profile={...device,period_nm:700,period_y_nm:400,layers}
  const drift={method:'translation',half_span_nm:[350,30]}
  const r=solve({...input,device:profile,select:{...select,drift,compare_harmonics:2}}).selection
  const d=r.drift
  check(d.evaluations===0 && d.effective_translation_nm[1]===0 &&
    r.refinement.status==='within_tolerance' && d.refinement.status==='unresolved',
    'motion invalidates the frozen model')
  near(d.refinement.mean.nominal_W,r.refinement.pair.reference.base*.001,1e-12)
  near(d.refinement.std_W,.001*.6*Math.hypot(...r.refinement.pair.reference.fringe)/Math.sqrt(2),1e-12)
  const samples=[r.refinement.pair.reference.nominal_W]
  for (const t of [-2/3,2/3]) {
    const rear={...layers[1],shift_x_nm:335+350*t,shift_y_nm:30*t}
    const coherent={source:'synthetic',inputs:[0,1].map(m=>({m,n:0,
      amplitude_sqrt_W:[1,0],jones:[[0,0],[1,0]]}))}
    const result=require('../os_photonics/crossed.cjs')({...profile,coherent,harmonics:2,
      layers:[layers[0],{indices:[[1]],thickness_nm:50},rear]}).coherent
    const output=result.orders.find(o=>o.side==='T' && o.m===0 && o.n===0)
    const [[a,b],[c,e]]=output.columns[1]
    // 80:20 mixture of opposite quarter-wave phase offsets yields mu=0.6i.
    const intensity=sign=>.0005*((a-sign*e)**2+(b+sign*c)**2)
    samples.push(.8*intensity(1)+.2*intensity(-1))
  }
  const mean=samples.reduce((a,b)=>a+b)/3
  near(d.refinement.mean.nominal_W,mean,1e-12)
  near(d.refinement.std_W,Math.hypot(...samples.map(v=>v-mean))/Math.sqrt(3),1e-12)
  let refused=false
  try {
    solve({...input,select:{...select,drift,tolerance:1,pair:{...select.pair,
      inputs:[inputOrder(0),{...inputOrder(0),side:'rear'}]}}})
  } catch(e) { refused=e instanceof RangeError && /Both gratings/.test(e.message) }
  check(refused,'reject displacement across two modulated profiles')
}

// Normal air-glass reflection of [1,i] reverses helicity in outgoing
// right-handed axes. A detector using the port p directly would swap
// pass and reject and overpredict the reflected signal by 100x.
{
  const inputs=['p','s'].map(polarization=>({side:'front',m:0,n:0,polarization,power_W:.0005}))
  const h=Math.SQRT1_2
  const analyzer={side:'front',m:0,n:0,jones:[[h,0],[0,h]],pass:.8,reject:.008}
  const pair={inputs,coherence:[0,1]}
  const select={metric:'pair_power',tolerance:.03,pair,analyzer}
  const air={...input,incident:[],device:{...device,period_nm:300,substrate_n:1.5,
    layers:device.layers.map(l=>({...l,indices:[[1]]}))}}
  const read=(side,mu)=>solve({...air,select:{...select,pair:{inputs,coherence:[0,mu]},
    analyzer:{...analyzer,side}}}).selection.pair.reference.nominal_W
  near(read('front',1),.001*.04*.008,1e-13)
  near(read('rear',1),.001*.96*.8,1e-13)
  near(read('front',0),.001*.04*(.8+.008)/2,1e-13)
  // Recover the projected signal independently from the laboratory
  // Stokes I,V of the reflected beam under circular illumination.
  const profile={...nearCutoff,gap_nm:50,incident:[],device:{...nearCutoff.device,
    layers:[device.layers[0],{...device.layers[1],shift_x_nm:60}]}}
  const y=solve({...profile,select})
  const s=y.selection
  const [p,q]=s.output_indices
  const [a,b]=s.pair.input_indices
  function detected(M) {
    const field=i=>[M[i][a][0]-M[i][b][1],M[i][a][1]+M[i][b][0]]
    const [x,u]=field(p),[z,v]=field(q)
    const I=x*x+u*u+z*z+v*v,V=2*(x*v-u*z)
    return .0005*((.8+.008)*I-(.8-.008)*V)/2
  }
  near(s.pair.reference.nominal_W,detected(y.reference_S),1e-13)
  near(s.trials[0].worst_W,Math.abs(detected(y.S)-detected(y.reference_S)),1e-12)
  check(s.chosen.retained.length===4 && s.trials[0].worst_W>50e-6,
    'polarized receiver resolves gap interference')
  const lab={axis:[0,0,-1],na:0,lab_axis:[0,0,1]}
  const empty=solve({...air,select:{...select,analyzer:{...lab,axis:[.6,0,-.8]}}}).selection
  check(empty.analyzer.empty && empty.pair.reference.nominal_W===0,'exclude before projecting')
  const invalidMode={outward_nm:10,center_nm:[0,0],coefficients:[{m:0,n:0,jones:[[1,0],[0,1]]}]}
  for (const bad of [{analyzer:{...lab,lab_axis:[1,0,0],mode:invalidMode}},{analyzer:lab},{analyzer:{...lab,lab_axis:[1e-10,0,1]}},
    {analyzer:{...analyzer,reject:.9}},
    {analyzer:{...analyzer,jones:[[1,0],[0,1]]}},{outputs:inputs}]) {
    let refused=false
    try { solve({...air,select:{...select,...bad}}) } catch(e) { refused=e instanceof RangeError }
    check(refused,'invalid analyzer')
  }
}

// The -1 order hits the cone axis strictly inside the band/angle box.
// All four corners and the actual operating point miss. Compare
// witnesses with the direct incident and grating momentum formula.
{
  const device={angle_deg:5,azimuth_deg:12,period_nm:720,period_y_nm:420,
    wavelength_nm:590,substrate_n:1.15,layers:[0,1].map(()=>({indices:[[1]],thickness_nm:70}))}
  const ray=(w,t)=>{
    const s=Math.sin(t*Math.PI/180),a=Math.PI/15
    const x=s*Math.cos(a)-w/720,y=s*Math.sin(a)
    return [x,y,-Math.sqrt(1-x*x-y*y)]
  }
  const axis=ray(600,4)
  const analyzer={axis,na:.005,lab_axis:[0,1,0]}
  const inputs=['p','s'].map(polarization=>({side:'rear',m:-1,n:0,polarization,power_W:.0005}))
  const domain={wavelength_nm:[580,620],angle_deg:[2,6]}
  const select={metric:'pair_power',tolerance:1e-6,pair:{inputs,coherence:[0,0]},analyzer,domain}
  const s=solve({...input,device,incident:[],select}).selection
  check(s.analyzer.empty && s.domain.status==='unresolved','nominal empty aperture is insufficient')
  const m=s.domain.orders.find(o=>o.m===-1 && !o.n).aperture
  near(m.best.wavelength_nm,600)
  near(m.best.angle_deg,4)
  near(m.best.margin_rad,Math.asin(.005))
  for (const w of domain.wavelength_nm) for (const a of domain.angle_deg) {
    const chord=Math.hypot(...ray(w,a).map((v,i)=>v-axis[i]))
    check(2*Math.asin(chord/2)>Math.asin(.005),'corner rejects -1')
  }
  check(m.corner_margins_rad.every(v=>v<0),'corner margins')
}

// Opt-in installed Python replay. Extract data only from the documentation.
// Run in an empty directory so the checkout cannot shadow the installation.
if (typeof process!=='undefined' &&
    process.argv.some(x=>['--installed-aperture','--installed-mode','--installed-exposure','--installed-domain'].includes(x))) {
  const fs=require('node:fs'),path=require('node:path')
  const doc=fs.readFileSync(path.join(__dirname,'../docs/crossedgap.md'),'utf8')
  const payload=doc.split('<!-- installed-aperture -->')[1].split('```json')[1].split('```')[0]
  const request=JSON.parse(payload)
  const domain=process.argv.includes('--installed-domain')
  if (domain) {
    Object.assign(request.device,{wavelength_nm:590,angle_deg:5})
    delete request.select.compare_harmonics
    request.select.domain={wavelength_nm:[580,620],angle_deg:[2,6]}
    Object.assign(request.select.analyzer,{na:.005,
      axis:[-.7651012059048665,.014503186401625725,-.6437466911038213]})
  }
  const exposure=process.argv.includes('--installed-exposure')
  const mode=exposure || process.argv.includes('--installed-mode')
  if (mode) {
    const patch=doc.split('<!-- installed-mode -->')[1].split('```json')[1].split('```')[0]
    request.select.analyzer.mode=JSON.parse(patch)
    Object.assign(request.select.pair,{coherence:[0,1],radius:0})
  }
  if (exposure) request.select.analyzer.mode.exposure={duration_s:.001,velocity_nm_s:[1080000,0]}
  const tmp=fs.mkdtempSync(path.join(require('node:os').tmpdir(),'gap-aperture-'))
  try {
    const script='import json, sys, os_photonics as op\n'+
      's=op.solve(json.load(sys.stdin))["result"]["selection"]\n'+
      'print(json.dumps(s))'
    const stdout=require('node:child_process').execFileSync(process.env.PYTHON||'python3',
      ['-I','-c',script],{cwd:tmp,input:JSON.stringify(request),encoding:'utf8'})
    const s=JSON.parse(stdout)
    if (domain) {
      check(s.analyzer.empty && s.domain.status==='unresolved','installed interior aperture event')
      near(s.domain.orders.find(o=>o.m===-1 && !o.n).aperture.best.wavelength_nm,600)
    } else if (exposure) {
      near(s.pair.reference.nominal_W,92.654359e-6,1e-11)
      near(s.pair.reference.exposure.interference_W,4.828593e-6,1e-11)
      near(s.refinement.combined.worst_W,.57533e-6,1e-11)
      check(s.refinement.status==='within_tolerance','installed receiver exposure')
    } else if (mode) {
      near(s.pair.reference.nominal_W,65.071557e-6,1e-11)
      near(s.pair.reference.resolved.nominal_W,253.584652e-6,1e-11)
      near(s.refinement.combined.worst_W,6.912776e-6,1e-11)
      check(s.refinement.status==='unresolved','installed coherent receiver')
    } else {
      near(s.pair.reference.nominal_W,255.88253e-6,1e-11)
      near(s.refinement.combined.worst_W,2.44401e-6,1e-11)
      check(s.chosen.retained.length===1 && s.refinement.status==='within_tolerance',
        'installed inclined aperture selection')
    }
  } finally { fs.rmdirSync(tmp) }
}
