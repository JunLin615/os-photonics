'use strict'
const ports=require('./crossedports.cjs')
const circuit=require('./circuit.cjs')
const multiport=require('./multiport.cjs')
const pi=Math.PI
function check(ok,msg) { if (!ok) throw new RangeError(msg) }
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0)
const positive=x=>Number.isFinite(x) && x>0
const label=p=>[p.m,p.n,p.polarization].join('/')
const scale=([a,b],t)=>[a*t,b*t]
const difference=(a,b)=>[a[0]-b[0],a[1]-b[1]]
const norm=a=>Math.hypot(...a.flat())

// Two single slabs share one periodic coordinate system. The second
// sees the same Bloch momentum, not generally the same incidence angle.
module.exports=function crossedgap({source,device,gap_nm:d,gap_n:g=1,atol,incident=[],evanescent_min,select}) {
  check(positive(d) && positive(g) && positive(atol) && Array.isArray(device?.layers) &&
    device.layers.length===2,'Supply two layers, positive gap_nm, gap_n and amplitude atol')
  const {wavelength_nm:w,period_nm:px,period_y_nm:py=px,incident_n:n=1,
    angle_deg:theta=0,azimuth_deg:phi=0,harmonics:H=1,layers:[a,b]}=device
  check(device.gap_min_amplitude===undefined && (evanescent_min===undefined ||
    Number.isFinite(evanescent_min) && evanescent_min>=0 && evanescent_min<=1),
    'Use top-level evanescent_min in [0,1]')
  const k=n*Math.sin(theta*pi/180),depth=a.thickness_nm
  check(Math.abs(k)<g,'The carrier must propagate in the gap')
  const complete={...device,layers:[a,{indices:[[g]],thickness_nm:d},b]}
  const full=ports({source,device:complete,incident})
  const left=ports({source,device:{...device,substrate_n:g,layers:[a]}})
  const right=ports({source,device:{...device,incident_n:g,angle_deg:Math.asin(k/g)*180/pi,layers:[b]}})
  const component=(r,id,start)=>({source:id+' '+source,wavelength_nm:w,S:r.S,
    channels:r.ports.map(p=>id+'/'+p.side+'/'+label(p)),
    reference_planes_nm:r.ports.map(p=>start+r.reference_planes_nm[p.side==='front'?0:1])})
  const components=[component(left,'A',0),component(right,'B',depth+d)]
  const links=[]
  left.ports.forEach((p,i)=>{
    if (p.side!=='rear') return
    const j=right.ports.findIndex(q=>q.side==='front' && label(p)===label(q))
    const q=right.ports[j]
    check(q && Math.hypot(...p.outgoing.map((x,m)=>x-q.incoming[m]))<1e-10,
      'Inconsistent link momentum')
    const sign=dot(p.E_out,q.E_in),phase=2*pi*p.q_over_k0*d/w
    check(Math.abs(Math.abs(sign)-1)<1e-10 && Math.abs(dot(p.E_in,q.E_out)-sign)<1e-10 &&
      phase<1e8,'Inconsistent link polarization or phase')
    links.push({source:'homogeneous gap',channels:[components[0].channels[i],components[1].channels[j]],
      through:scale([Math.cos(phase),Math.sin(phase)],Math.sign(sign))})
  })
  const outside=left.ports.filter(p=>p.side==='front').concat(right.ports.filter(p=>p.side==='rear'))
  check(outside.length===full.ports.length && outside.length<=32 &&
    links.length===right.ports.filter(p=>p.side==='front').length &&
    outside.length+2*links.length<=64,'Unsupported channel count or unmatched ports')
  const signs=outside.map((p,i)=>{
    const q=full.ports[i],sign=dot(p.E_in,q.E_in)
    check(p.side===q.side && label(p)===label(q) && Math.abs(Math.abs(sign)-1)<1e-10 &&
      Math.abs(dot(p.E_out,q.E_out)-sign)<1e-10,'External basis mismatch')
    return Math.sign(sign)
  })
  // circuit uses W/m. Divide per-cell power by the y period in meters.
  const width=py*1e-9
  const drive=full.incoming.map((v,i)=>scale(v,signs[i]/Math.sqrt(width)))
  const input={wavelength_nm:w,components,links,incident:drive,tolerance:1e-8}
  const network=circuit(input)
  // Closest retained closed gap order. Evanescent attenuation alone
  // does not account for coupling or resonant buildup.
  const sx=k*Math.cos((phi%360)*pi/180),sy=k*Math.sin((phi%360)*pi/180)
  const closed=[]
  let slowest=null
  for (let m=-H;m<=H;m++) for (let n=-H;n<=H;n++) {
    const r=-(g*g-(sx+m*w/px)**2-(sy+n*w/py)**2)
    if (!(r>0)) continue
    const length_nm=w/(2*pi*Math.sqrt(r))
    const item={m,n,length_nm,amplitude:Math.exp(-Math.sqrt(r)*(2*pi*d/w))}
    closed.push(item)
    if (!slowest || length_nm>slowest.length_nm) slowest=item
  }
  const info={source,device,gap_n:g,gap_nm:d,atol,slowest,ports:full.ports,
    reference_planes_nm:full.reference_planes_nm,reference_S:full.S,
    circuit_input:input,circuit_to_ports_sign:signs,incident_W:full.incident_W,
    reference_outgoing:full.outgoing,reference_deficit_W:full.deficit_W,
    warnings:['same_harmonic_cutoff','check_harmonic_refinement','propagating_links_only']}
  function filtered(threshold) {
    const evanescent_min=threshold
    const trial=ports({source,device:{...complete,gap_min_amplitude:evanescent_min},incident})
    const retained=closed.filter(o=>evanescent_min<1 && o.amplitude>=evanescent_min*(1-1e-12))
    const error=trial.S.map((row,i)=>row.map((z,j)=>difference(z,full.S[i][j])))
    const error_frobenius=norm(error.flat())
    const output_error_sqrt_W=norm(trial.outgoing.map((z,i)=>difference(z,full.outgoing[i])))
    return {evanescent_min,retained,closed_count:closed.length,S:trial.S,
      outgoing:trial.outgoing,deficit_W:trial.deficit_W,error_frobenius,output_error_sqrt_W,
      reciprocity_error:trial.reciprocity_error,passive:trial.passive_at_1e_8,
      status:error_frobenius<=atol && trial.passive_at_1e_8 && full.passive_at_1e_8?
        'within_tolerance':'unresolved'}
  }
  check(select===undefined || evanescent_min===undefined,'Choose select or evanescent_min')
  if (evanescent_min!==undefined) info.evanescent=filtered(evanescent_min)
  if (select!==undefined) info.selection=choose(select,closed,full,filtered,w,H)
  if (!network.S) return {...info,status:'unresolved',S:null}
  const S=network.S.map((row,i)=>row.map((z,j)=>scale(z,signs[i]*signs[j])))
  const error=S.map((row,i)=>row.map((z,j)=>difference(z,full.S[i][j])))
  const error_frobenius=norm(error.flat())
  const column_errors=S.map((_,j)=>norm(error.map(row=>row[j])))
  const outgoing=network.outgoing.map((v,i)=>scale(v,signs[i]*Math.sqrt(width)))
  const output_error_sqrt_W=norm(outgoing.map((z,i)=>difference(z,full.outgoing[i])))
  const incident_bound_sqrt_W=error_frobenius*Math.sqrt(full.incident_W)
  const deficit_W=full.incident_W-norm(outgoing)**2
  check([error_frobenius,incident_bound_sqrt_W,output_error_sqrt_W,deficit_W].every(Number.isFinite),
    'Unresolved cascade scale')
  return {...info,S,error_frobenius,column_errors,outgoing,deficit_W,output_error_sqrt_W,
    incident_bound_sqrt_W,condition_inf:network.condition_inf,relative_residual:network.relative_residual,
    component_deficits_W:network.component_deficits_W_m.map(v=>v*width),
    passive:network.passive,reference_passive:full.passive_at_1e_8,
    status:error_frobenius<=atol && network.passive && full.passive_at_1e_8?'within_tolerance':'unresolved'}
}

// Compare projected operators against the uncut stack at fixed Fourier
// support. No monotonicity assumption: evaluate each prefix in order.
function choose(spec,closed,full,filtered,w,H) {
  check(spec && typeof spec==='object' && !Array.isArray(spec) &&
    Object.keys(spec).every(k=>['metric','tolerance','max_trials','outputs'].includes(k)),
    'Unknown selection parameter')
  const {metric='amplitude',tolerance,max_trials=4,outputs}=spec??{}
  check(['amplitude','power'].includes(metric) && positive(tolerance) &&
    Number.isInteger(max_trials) && max_trials>=1 && max_trials<=8,
    'Use amplitude or power, positive tolerance and 1..8 trials')
  const channels=full.ports.map((p,i)=>String(i)),N=channels.length
  check(outputs===undefined || Array.isArray(outputs) && outputs.length>0 &&
    outputs.every(o=>o && Number.isInteger(o.m) && Number.isInteger(o.n)),
    'Specify a nonempty output channel list')
  const rows=outputs===undefined?channels.map((_,i)=>i):outputs.map(o=>
    full.ports.findIndex(p=>p.side===o.side && p.m===o.m && p.n===o.n && p.polarization===o.polarization))
  check(!rows.includes(-1) && new Set(rows).size===rows.length,'Unknown or duplicate output')
  const levels=[1]
  const sorted=closed.slice().sort((a,b)=>b.amplitude-a.amplitude)
  for (const {amplitude} of sorted) {
    if (levels.length===1 || amplitude<levels.at(-1)*(1-1e-12)) levels.push(Math.min(1-Number.EPSILON,amplitude))
  }
  // Include all tails at the last level, even if exponentials underflow.
  if (levels.length>1) levels[levels.length-1]=0
  const trials=[]
  const result={metric,tolerance,max_trials,output_indices:rows,trials,levels:levels.length,
    status:'unresolved',chosen:null}
  const budget=full.evaluations*3*(2*H+1)**6
  for (const threshold of levels) {
    if (trials.length>=max_trials || (trials.length+1)*budget>220000) {
      result.reason='trial_budget'
      break
    }
    const test=filtered(threshold)
    const delta=test.S.map((row,i)=>row.map((z,j)=>rows.includes(i)?difference(z,full.S[i][j]):[0,0]))
    const operator=metric==='amplitude'?delta:powerDifference(test.S,full.S,rows)
    const size=norm(operator.flat())
    let worst=0,witness=channels.map((_,i)=>[Number(i===0),0])
    if (size>0) {
      const fit=multiport({source:'normalized output difference',wavelength_nm:w,channels,
        trials:channels.map((_,j)=>({incident:channels.map((_,i)=>[Number(i===j),0]),
          outgoing:operator.map(row=>scale(row[j],1/size))}))})
      worst=size*Math.sqrt(fit.max_power_gain)
      witness=fit.worst_incident
      if (metric==='power') {
        // Degenerate opposite eigenvalues can mix in an SVD. Resolve
        // one sign by projecting onto v +/- H v / sigma.
        const y=apply(operator,witness)
        const sign=y.reduce((s,z,i)=>s+dot(z,witness[i]),0)>=0?1:-1
        const v=witness.map((z,i)=>difference(z,scale(y[i],-sign/worst)))
        const length=norm(v)
        witness=v.map(z=>scale(z,1/length))
      }
    }
    const y=apply(operator,witness)
    const achieved=metric==='amplitude'?norm(y):Math.abs(y.reduce((s,z,i)=>s+dot(z,witness[i]),0))
    check(Math.abs(worst-achieved)<=1e-9*Math.max(size,Number.MIN_VALUE),'Unresolved witness norm')
    const accepted=worst<=tolerance && full.passive_at_1e_8 && test.passive
    trials.push({evanescent_min:threshold,retained_count:test.retained.length,
      worst,witness,achieved,error_frobenius:test.error_frobenius,accepted})
    if (accepted) {
      result.status='within_tolerance'
      result.chosen=test
      return result
    }
  }
  result.reason??='no_accepted_prefix'
  return result
}

const product=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const sum=([a,b],[c,d])=>[a+c,b+d]
const apply=(M,v)=>M.map(row=>row.reduce((s,z,i)=>sum(s,product(z,v[i])),[0,0]))
function powerDifference(A,B,rows) {
  const gram=(M,k,i,j)=>product([M[k][i][0],-M[k][i][1]],M[k][j])
  return A.map((row,i)=>row.map((_,j)=>rows.reduce((s,k)=>
    sum(s,difference(gram(A,k,i,j),gram(B,k,i,j))),[0,0])))
}
