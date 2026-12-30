'use strict'
const crossed=require('./crossed.cjs')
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
  if (select!==undefined) {
    const refine=select?.compare_harmonics
    const restricted=theta!==0 || full.ports.length!==4
    check(refine===undefined || (refine===2 && H===1 && (!restricted || select.metric==='pair_power')),
      'Compare H=1 to H=2. Tilted or multiple-order refinement requires pair_power')
    info.selection=choose(select,closed,full,filtered,w,H)
    if (select.domain!==undefined)
      info.selection.domain=domainReport(select.domain,device,g,info.selection.analyzer)
    if (refine!==undefined) {
      const profile={...complete,harmonics:refine}
      const high=restricted?pairColumns(source,profile,full,info.selection.pair.input_indices):
        ports({source,device:profile})
      info.selection.refinement=compareSupports(select,info.selection,full,high,w)
    }
    if (select.drift!==undefined) info.selection.drift=select.drift?.method==='translation'?
      translationDrift(select,info.selection,complete,full):
      averageDrift(select,info.selection,source,complete,full)
  }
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
  const pairMode=spec?.metric==='pair_power'
  check(spec && typeof spec==='object' && !Array.isArray(spec) &&
    Object.keys(spec).every(k=>['metric','tolerance','max_trials','outputs','compare_harmonics'].includes(k) || (pairMode && ['pair','drift','analyzer','domain'].includes(k))),
    'Unknown selection parameter')
  const {metric='amplitude',tolerance,max_trials=4,outputs}=spec??{}
  check(['amplitude','power','pair_power'].includes(metric) && positive(tolerance) &&
    Number.isInteger(max_trials) && max_trials>=1 && max_trials<=8,
    'Use amplitude, power or pair_power, positive tolerance and 1..8 trials')
  const channels=full.ports.map((p,i)=>String(i))
  check(outputs===undefined || Array.isArray(outputs) && outputs.length>0 &&
    outputs.every(o=>o && Number.isInteger(o.m) && Number.isInteger(o.n)),
    'Specify a nonempty output channel list')
  check(spec.analyzer===undefined || outputs===undefined,'Choose analyzer or outputs')
  const analyzer=spec.analyzer===undefined?null:spec.analyzer?.lab_axis!==undefined?
    aperture(spec.analyzer,full):receiver(spec.analyzer,full.ports)
  check(!analyzer?.mode?.exposure || spec.drift===undefined,
    'Receiver exposure requires a stationary grating pair')
  const rows=analyzer?analyzer.rows:outputs===undefined?channels.map((_,i)=>i):outputs.map(o=>
    full.ports.findIndex(p=>p.side===o.side && p.m===o.m && p.n===o.n && p.polarization===o.polarization))
  check(!analyzer?.mode || spec.drift?.method!=='translation',
    'Inter-order phases require numerical drift')
  check(!rows.includes(-1) && new Set(rows).size===rows.length,'Unknown or duplicate output')
  const pair=pairMode?pairResponse(spec.pair,full,rows,analyzer):null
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
  if (pair) result.pair=pair.info
  if (analyzer) result.analyzer=analyzer
  const budget=full.evaluations*3*(2*H+1)**6
  for (const threshold of levels) {
    if (trials.length>=max_trials || (trials.length+1)*budget>220000) {
      result.reason='trial_budget'
      break
    }
    const test=filtered(threshold)
    const score=pair?pair.compare(test.S):worstCase(test,full,rows,channels,metric,w)
    const accepted=score.worst<=tolerance && full.passive_at_1e_8 && test.passive
    trials.push({evanescent_min:threshold,retained_count:test.retained.length,
      ...score,error_frobenius:test.error_frobenius,accepted})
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

function worstCase(test,full,rows,channels,metric,w) {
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
  return {worst,witness,achieved}
}

// Pair statistics at the exterior reference planes. The same uncertain
// correlation drives both matrices, so subtract their fringe coefficients
// before maximizing over the allowed coherence disk.
function pairResponse(pair,full,rows,analyzer) {
  const {inputs,coherence,radius=0}=pair??{}
  check(pair && Object.keys(pair).every(k=>['inputs','coherence','radius'].includes(k)) &&
    Array.isArray(inputs) && inputs.length===2 && inputs.every(p=>positive(p?.power_W)) &&
    Array.isArray(coherence) && coherence.length===2 && coherence.every(Number.isFinite) &&
    Number.isFinite(radius) && radius>=0 && Math.hypot(...coherence)+radius<=1,
    'Supply two positive input powers and a coherence disk inside the unit circle')
  const [a,b]=inputs.map(q=>full.ports.findIndex(p=>p.side===q.side && p.m===q.m &&
    p.n===q.n && p.polarization===q.polarization))
  const total=inputs[0].power_W+inputs[1].power_W
  check(a>=0 && b>=0 && a!==b && Number.isFinite(total),'Use distinct open channels and finite total power')
  const [p,q]=inputs.map(i=>i.power_W/total)
  // P / total = base + Re(coherence * fringe), coherence = <a* b>/sqrt(Pa Pb).
  const filters=analyzer?.orders?.filter(o=>o.accepted)??(analyzer?[analyzer]:null)
  function receive(S,filtersUsed=filters) {
    const coefficients=filtersUsed?filtersUsed.flatMap(({rows:[i,j],projections})=>
      projections.map(([u,v])=>[a,b].map(k=>sum(product(u,S[i][k]),product(v,S[j][k]))))):
      rows.map(i=>[S[i][a],S[i][b]])
    if (!analyzer?.mode || filtersUsed!==filters) return measure(coefficients)
    const resolved=measure(coefficients)
    const coupling=[0,1].map(j=>coefficients.reduce((z,row,i)=>
      sum(z,product(analyzer.mode.projection[i],row[j])),[0,0]))
    const midpoint=measure([coupling])
    const gate=analyzer.mode.exposure
    let modal=midpoint
    if (gate) {
      // Group the two polarizations before forming inter-order beats.
      // Keep the Bloch carrier out of the relative phase calculation.
      const rows=filters.map((_,i)=>[0,1].map(j=>sum(
        product(analyzer.mode.projection[2*i],coefficients[2*i][j]),
        product(analyzer.mode.projection[2*i+1],coefficients[2*i+1][j]))))
      const diagonal=measure(rows)
      let base=diagonal.base,fringe=diagonal.fringe
      const inner=([a,b],y)=>product([a,-b],y)
      for (const {i,j,factor} of gate.beats) {
        const [u,v]=rows[i],[x,y]=rows[j]
        base+=2*factor*(p*dot(u,x)+q*dot(v,y))
        fringe=sum(fringe,scale(sum(inner(u,y),inner(x,v)),2*Math.sqrt(p*q)*factor))
      }
      check(base+1e-11>=norm(fringe),'Unresolved negative exposure power')
      modal=response(base,fringe)
      const energy_J=modal.nominal_W*gate.duration_s
      check(Number.isFinite(energy_J),'Unresolved exposure energy')
      modal.exposure={midpoint:{...midpoint,coupling},diagonal,
        interference_W:modal.nominal_W-diagonal.nominal_W,energy_J}
    }
    // A unit detector vector is a contraction for every input coherence.
    check(modal.base+norm(difference(modal.fringe,resolved.fringe))<=resolved.base+1e-10,
      'Modal power exceeds aperture power')
    return gate?{...modal,resolved}:{...modal,coupling,resolved}
  }
  function measure(coefficients) {
    let base=0,fringe=[0,0]
    for (const [x,y] of coefficients) {
      base+=p*dot(x,x)+q*dot(y,y)
      fringe=sum(fringe,scale(product([x[0],-x[1]],y),2*Math.sqrt(p)*Math.sqrt(q)))
    }
    return response(base,fringe)
  }
  function response(base,fringe) {
    const nominal_W=total*(base+product(coherence,fringe)[0])
    const span=total*radius*Math.hypot(...fringe)
    check(Number.isFinite(nominal_W+span),'Unresolved received power')
    return {base,fringe,nominal_W,range_W:[nominal_W-span,nominal_W+span]}
  }
  const reference=receive(full.S)
  if (analyzer?.orders) (reference.resolved??reference).by_order=filters.map(o=>({
    m:o.m,n:o.n,...receive(full.S,[o])}))
  return {
    info:{input_indices:[a,b],incident_W:total,coherence,radius,reference},
    response,receive,
    compare(S) { return compare(receive(S),reference) },
    compareMeans:compare
  }
  function compare(candidate,reference) {
    const delta=difference(candidate.fringe,reference.fringe)
    const bias=candidate.base-reference.base
    const center=bias+product(coherence,delta)[0],length=Math.hypot(...delta)
    const worst=Math.abs(center)+radius*length
    const sign=center<0?-1:1
    const worst_coherence=length?sum(coherence,[sign*radius*delta[0]/length,-sign*radius*delta[1]/length]):coherence
    const achieved=Math.abs(bias+product(worst_coherence,delta)[0])
    check(Number.isFinite(worst*total) && Math.abs(achieved-worst)<1e-12,'Unresolved coherence extremum')
    return {candidate,worst,achieved,worst_coherence,worst_W:worst*total,nominal_error_W:center*total}
  }
}

// Evaluate the chosen low-support approximation against an unfiltered
// larger basis. Both comparisons share a receiver and phase convention.
// Keep the signed nominal differences (pair mode) and maximize the joint
// error directly, since the two separate extrema need not coincide.
function compareSupports(spec,selection,low,high,w) {
  check(high.ports.length===low.ports.length && low.ports.every((p,i)=>{
    const q=high.ports[i]
    return p.side===q.side && label(p)===label(q) &&
      ['incoming','outgoing','E_in','E_out'].every(k=>
        Math.hypot(...p[k].map((v,j)=>v-q[k][j]))<1e-10)
  }) && high.reference_planes_nm.every((v,i)=>v===low.reference_planes_nm[i]),
    'Harmonic comparison requires identical exterior channels, bases and planes')
  const {metric,output_indices:rows,chosen,tolerance}=selection
  const channels=high.ports.map((_,i)=>String(i))
  const pair=metric==='pair_power'?pairResponse(spec.pair,high,rows,selection.analyzer):null
  const compare=r=>pair?pair.compare(r.S):worstCase(r,high,rows,channels,metric,w)
  const harmonic=compare(low),combined=chosen?compare(chosen):null
  const omission=chosen?selection.trials.at(-1).worst:null
  const passive=low.passive_at_1e_8 && high.passive_at_1e_8
  const stable=passive && chosen!==null && harmonic.worst<=tolerance && combined.worst<=tolerance
  return {harmonics:2,...(high.restricted?{reference_columns:high.restricted}:{reference_S:high.S}),
    reference_passive:high.passive_at_1e_8,
    ...(pair?{pair:pair.info}:{}),harmonic,combined,
    triangle_bound:chosen?omission+harmonic.worst:null,
    status:stable?'within_tolerance':'unresolved',
    warnings:['two_supports_only','no_continuum_error_bound']}
}

// Two columns suffice for all coherence states of the specified pair.
// Use the exterior axes of the low-support solve as the common basis.
// One launch per side at most for different orders. For p,s of the
// same nonzero order, pair each launch with a discarded zero order.
function pairColumns(source,device,low,indices) {
  const {ports,reference_planes_nm}=low
  const S=ports.map(()=>Array(ports.length).fill(null))
  const {incident_n:ni=1,substrate_n:ns=1,angle_deg:theta=0}=device
  const opposite={...device,incident_n:ns,substrate_n:ni,layers:device.layers.slice().reverse(),
    angle_deg:Math.asin(ni*Math.sin(theta*pi/180)/ns)*180/pi}
  const axis=(entry,p,incoming,front)=>{
    const sign=dot(entry.s_axis,p.s_axis)
    const [x,y,z]=entry.direction
    const direction=incoming?p.incoming:p.outgoing
    check(Math.abs(Math.abs(sign)-1)<1e-10 &&
      Math.hypot(x-direction[0],y-direction[1],(front?z:-z)-direction[2])<1e-10,
      'Inconsistent refined port axis')
    return Math.sign(sign)
  }
  const pair=indices.map(i=>ports[i])
  const together=pair[0].side===pair[1].side &&
    (pair[0].m!==pair[1].m || pair[0].n!==pair[1].n || (!pair[0].m && !pair[0].n))
  let evaluations=0,previous
  for (const [index,i] of indices.entries()) {
    const p=ports[i],front=p.side==='front'
    const profile=front?device:opposite
    const launch=q=>({m:q.m,n:q.n,amplitude_sqrt_W:[1,0],
      jones:q.polarization==='p'?[[1,0],[0,0]]:[[0,0],[1,0]]})
    // crossed already produces both zero-order polarizations. Excite
    // nonzero orders explicitly, with a second distinct order.
    const useJones=together?pair.every(q=>!q.m && !q.n):!p.m && !p.n
    if (!together || index===0) {
      const inputs=together?pair.map(launch):[launch(p),launch({m:0,n:0,polarization:'p'})]
      previous=useJones?crossed(profile):crossed({...profile,coherent:{source,inputs}}).coherent
      evaluations++
    }
    const result=previous
    const col=useJones?Number(p.polarization==='s'):(together?index:0)
    const input=useJones?result.incident:result.inputs[col]
    const incoming=axis(input,p,true,front)
    check(result.orders.length*2===ports.length,'Refinement changed exterior order coverage')
    ports.forEach((q,j)=>{
      const reflection=q.side===p.side
      const o=result.orders.find(o=>o.m===q.m && o.n===q.n && o.side===(reflection?'R':'T'))
      check(o,'Missing refined output')
      const u=q.polarization==='s'?1:0
      const sign=incoming*axis(o,q,false,front)*(reflection && u===0?-1:1)
      S[j][i]=scale((o.columns??o.jones)[u][col],sign)
    })
  }
  // Largest eigenvalue of the two-column Gram matrix bounds power
  // gain for every coherent drive in this subspace, including mixtures.
  const columns=S.map(row=>indices.map(i=>row[i]))
  let a=0,b=0,c=[0,0]
  for (const [x,y] of columns) {
    a+=dot(x,x)
    b+=dot(y,y)
    c=sum(c,product([x[0],-x[1]],y))
  }
  const gain=(a+b+Math.hypot(a-b,2*c[0],2*c[1]))/2
  check(Number.isFinite(gain),'Unresolved refined power gain')
  return {S,ports,reference_planes_nm,passive_at_1e_8:gain<=1+1e-8,
    restricted:{input_indices:indices,columns,max_power_gain:gain,evaluations}}
}

// Quasistatic, uniformly distributed displacement of the rear pattern.
// Average detector power coefficients before extremizing over coherence.
// The carrier, illumination phases and detector stay fixed in the lab.
function averageDrift(spec,selection,source,device,full) {
  const {half_span_nm:v,atol_W,panels=1}=spec.drift??{}
  const {period_nm:px,period_y_nm:py=px,harmonics:H=1,layers}=device
  check(H===1 && Array.isArray(v) && v.length===2 && v.every(Number.isFinite) &&
    Math.hypot(...v)>0 && positive(atol_W) && Number.isInteger(panels) && panels>=1 && panels<=4 &&
    Object.keys(spec.drift).every(k=>['half_span_nm','atol_W','panels'].includes(k)) &&
    Math.max(Math.abs(v[0])/px,Math.abs(v[1])/py)<=panels/4,
    'Drift needs H=1, positive atol_W, a nonzero half_span_nm vector and 1..4 panels covering at most half a period each')
  const [front,gap,rear]=layers
  const pair=pairResponse(spec.pair,full,selection.output_indices,selection.analyzer)
  const {reference,input_indices}=pair.info
  const center=[(rear.shift_x_nm??0)%px,(rear.shift_y_nm??0)%py]
  let evaluations=0,passive=full.passive_at_1e_8
  const records=new Map()
  function sample(t) {
    if (records.has(t)) return records.get(t)
    let value=reference
    if (t!==0) {
      const shifted={...rear,shift_x_nm:center[0]+t*v[0],shift_y_nm:center[1]+t*v[1]}
      const r=pairColumns(source,{...device,layers:[front,gap,shifted]},full,input_indices)
      passive=passive && r.passive_at_1e_8
      evaluations+=r.restricted.evaluations
      value=pair.receive(r.S)
    }
    records.set(t,value)
    return value
  }
  function average(rule) {
    const points=[]
    for (let i=0;i<panels;i++) for (const [x,w] of rule) {
      const t=(2*i+1-panels+x)/panels
      points.push({t,weight:w/(2*panels),...sample(t)})
    }
    let base=0,fringe=[0,0]
    for (const p of points) {
      base+=p.weight*p.base
      fringe=sum(fringe,scale(p.fringe,p.weight))
    }
    const mean=pair.response(base,fringe)
    const std_W=Math.hypot(...points.map(p=>Math.sqrt(p.weight)*(p.nominal_W-mean.nominal_W)))
    return {mean,std_W,points}
  }
  const both=(x,w)=>[[-x,w],[x,w]]
  const coarse=average([[0,8/9],...both(Math.sqrt(3/5),5/9)])
  const fine=average([[0,128/225],...both(.5384693101056831,.4786286704993665),
    ...both(.906179845938664,.2369268850561891)])
  const integration=pair.compareMeans(coarse.mean,fine.mean)
  const std_change_W=Math.abs(fine.std_W-coarse.std_W)
  const physical=pair.compareMeans(fine.mean,reference)
  const frozen=selection.chosen?pair.compareMeans(selection.trials.at(-1).candidate,fine.mean):null
  const resolved=passive && Math.max(integration.worst_W,std_change_W)<=atol_W
  return {half_span_nm:v,panels,atol_W,passive,evaluations,...fine,
    integration,std_change_W,physical,frozen,
    quadrature_status:resolved?'within_tolerance':'unresolved',
    frozen_status:resolved && frozen && frozen.worst<=selection.tolerance?'within_tolerance':'unresolved',
    warnings:['uniform_line_displacement','fixed_coherence','same_harmonic_cutoff','quadrature_difference_only']}
}

// The rear displacement on an axis translates the entire stack if
// the front is invariant there, and has no effect if the rear is.
// In each receiver row the outgoing phase cancels, leaving the same
// difference of incident reciprocal vectors for every interference term.
function translationDrift(spec,selection,device,full) {
  const {half_span_nm:v}=spec.drift
  const {period_nm:px,period_y_nm:py=px,layers}=device
  check(Array.isArray(v) && v.length===2 && v.every(Number.isFinite) && Math.hypot(...v)>0 &&
    Object.keys(spec.drift).every(k=>['method','half_span_nm'].includes(k)),
    'Translation drift takes only method and nonzero half_span_nm')
  function invariant({indices},axis) {
    return indices.every(row=>row.every((z,x)=>{
      const ref=axis===0?row[0]:indices[0][x]
      const [n,k]=Array.isArray(z)?z:[z,0]
      const [m,h]=Array.isArray(ref)?ref:[ref,0]
      return n===m && k===h
    }))
  }
  const effective=v.map((d,i)=>{
    if (d===0 || invariant(layers[2],i)) return 0
    check(invariant(layers[0],i),'Both gratings vary along a moving axis. Use numerical drift')
    return d
  })
  const pair=pairResponse(spec.pair,full,selection.output_indices,selection.analyzer)
  const {input_indices,incident_W,coherence,reference}=pair.info
  const [a,b]=input_indices.map(i=>full.ports[i])
  const u=2*pi*((b.m-a.m)*(effective[0]/px)+(b.n-a.n)*(effective[1]/py))
  check(Math.abs(u)<=1e6,'Translation phase outside numerical range')
  const sinc=x=>x===0?1:Math.sin(x)/x
  const factor=sinc(u),x=u*u
  // Avoid subtracting two nearly equal unit moments for small excursions.
  const vc=x<1e-4?x*x*(1/45-x/315):Math.max(0,(1+sinc(2*u))/2-factor*factor)
  const vs=x<1e-4?x*(1/3-x/15+2*x*x/315):(1-sinc(2*u))/2
  function moments(r) {
    const [c,s]=product(coherence,r.fringe)
    return {mean:pair.response(r.base,scale(r.fringe,factor)),
      std_W:incident_W*Math.hypot(c*Math.sqrt(vc),s*Math.sqrt(vs))}
  }
  const low=moments(reference)
  const chosen=selection.chosen?selection.trials.at(-1).candidate:null
  const frozen=chosen?pair.compareMeans(chosen,low.mean):null
  const ok=frozen && frozen.worst<=selection.tolerance
  const result={method:'translation',half_span_nm:v,effective_translation_nm:effective,
    phase_half_span_rad:u,fringe_factor:factor,evaluations:0,...low,
    physical:pair.compareMeans(low.mean,reference),frozen,
    frozen_status:ok?'within_tolerance':'unresolved',
    warnings:['uniform_line_displacement','fixed_coherence','finite_harmonic_support']}
  if (selection.refinement) {
    const r=selection.refinement,high=moments(r.pair.reference)
    const harmonic=pair.compareMeans(low.mean,high.mean)
    const combined=chosen?pair.compareMeans(chosen,high.mean):null
    result.refinement={harmonics:r.harmonics,...high,harmonic,combined,
      std_change_W:Math.abs(high.std_W-low.std_W),
      status:ok && r.reference_passive && harmonic.worst<=selection.tolerance &&
        combined.worst<=selection.tolerance?'within_tolerance':'unresolved'}
  }
  return result
}

// A polarization-sensitive detector on a single outgoing order. Define
// Jones components in a right-handed (s cross k, s, k) frame. The front
// p port uses the opposite sign to keep tangential E aligned on return.
function receiver(spec,ports) {
  const {side,m,n,jones,pass=1,reject=0}=spec??{}
  check(spec && Object.keys(spec).every(k=>['side','m','n','jones','pass','reject'].includes(k)) &&
    Number.isInteger(m) && Number.isInteger(n) &&
    Array.isArray(jones) && jones.length===2 && jones.every(z=>
      Array.isArray(z) && z.length===2 && z.every(Number.isFinite)) &&
    Math.abs(norm(jones)-1)<1e-12 && Number.isFinite(pass) && Number.isFinite(reject) &&
    pass>0 && reject>=0 && pass<=1 && reject<=pass,
    'Supply a unit analyzer Jones pair and 0 <= reject <= pass <= 1 with pass positive')
  const rows=['p','s'].map(pol=>ports.findIndex(p=>p.side===side && p.m===m &&
    p.n===n && p.polarization===pol))
  check(!rows.includes(-1),'Analyzer order is not open')
  const {outgoing:k,E_out:s}=ports[rows[1]]
  const p=s.map((_,i)=>s[(i+1)%3]*k[(i+2)%3]-s[(i+2)%3]*k[(i+1)%3])
  const sign=dot(p,ports[rows[0]].E_out)
  check(Math.abs(Math.abs(sign)-1)<1e-10,'Unresolved analyzer frame')
  const [u,v]=jones,conj=([r,t])=>[r,-t]
  const projections=[
    [scale(conj(u),Math.sign(sign)*Math.sqrt(pass)),scale(conj(v),Math.sqrt(pass))],
    [scale(v,-Math.sign(sign)*Math.sqrt(reject)),scale(u,Math.sqrt(reject))]]
  return {side,m,n,jones,pass,reject,rows,p_axis:p,s_axis:s,direction:k,projections}
}

// Project a real laboratory axis into each accepted transverse plane.
// Use orthonormal electric port axes to avoid subtracting nearly parallel
// vectors. The output ports are already normalized to z-plane power.
function aperture(spec,{ports,device,reference_planes_nm}) {
  const {axis,na,lab_axis,pass=1,reject=0}=spec
  const unit=v=>Array.isArray(v) && v.length===3 && v.every(Number.isFinite) &&
    Math.abs(Math.hypot(...v)-1)<1e-12
  check(Object.keys(spec).every(k=>['axis','na','lab_axis','pass','reject','mode'].includes(k)) &&
    unit(axis) && axis[2]!==0 && unit(lab_axis) && Number.isFinite(pass) &&
    Number.isFinite(reject) && pass>0 && pass<=1 && reject>=0 && reject<=pass,
    'Use unit receiver and laboratory axes, nonzero receiver z and valid power transmissions')
  const side=axis[2]>0?'rear':'front'
  const index=(side==='rear'?device.substrate_n:device.incident_n)??1
  check(Number.isFinite(na) && na>=0 && na<=index,'Invalid exterior NA')
  const half_angle_rad=Math.asin(na/index)
  const orders=[]
  ports.forEach((port,i)=>{
    if (port.side!==side || port.polarization!=='p') return
    const {m,n,outgoing:k,E_out:p}=port
    const j=ports.findIndex(q=>q.side===side && q.m===m && q.n===n && q.polarization==='s')
    check(j>=0,'Missing orthogonal output')
    const s=ports[j].E_out
    const cross=axis.map((_,u)=>axis[(u+1)%3]*k[(u+2)%3]-axis[(u+2)%3]*k[(u+1)%3])
    const margin_rad=half_angle_rad-Math.atan2(Math.hypot(...cross),dot(axis,k))
    const order={m,n,direction:k,margin_rad,accepted:margin_rad>=-1e-14}
    orders.push(order)
    if (!order.accepted) return
    const x=dot(lab_axis,p),y=dot(lab_axis,s),length=Math.hypot(x,y)
    check(length>1e-8,'Degenerate laboratory analyzer at accepted order ('+m+','+n+')')
    const a=x/length,b=y/length
    const transverse=p.map((v,h)=>a*v+b*s[h])
    check(Math.abs(dot(k,transverse))<1e-10 && unit(transverse),'Unresolved transverse axis')
    // Second transverse direction = k cross transverse. Its sign
    // matters when another order is combined in the same mode.
    const h=side==='front'?-1:1
    const projections=[[[a*Math.sqrt(pass),0],[b*Math.sqrt(pass),0]],
      [[-h*b*Math.sqrt(reject),0],[h*a*Math.sqrt(reject),0]]]
    Object.assign(order,{rows:[i,j],projection_norm:length,transverse,projections})
  })
  const rows=orders.flatMap(o=>o.rows??[])
  const result={side,axis,lab_axis,pass,reject,index,na,half_angle_rad,orders,rows,empty:!rows.length}
  if (spec.mode!==undefined) result.mode=refocus(spec.mode,result,reference_planes_nm,device)
  return result
}

// Analyzer channels at the surface -> one power-normalized outgoing
// mode at an outward reference plane. Lateral displacement of the mode
// contributes +k_parallel dot center to the conjugated overlap.
function refocus(spec,{orders,index,side},planes,device) {
  const {wavelength_nm:w,period_nm:px,period_y_nm:py=px}=device
  const {outward_nm:d,center_nm:center,coefficients}=spec??{}
  const accepted=orders.filter(o=>o.accepted)
  check(spec && Object.keys(spec).every(k=>['outward_nm','center_nm','coefficients','exposure'].includes(k)) &&
    Number.isFinite(d) && d>=0 && Array.isArray(center) && center.length===2 &&
    center.every(Number.isFinite) && Array.isArray(coefficients) && coefficients.length>0 &&
    coefficients.length<=accepted.length,'Supply mode plane, center and admitted coefficients')
  const used=new Set(),projection=accepted.flatMap(()=>[[0,0],[0,0]])
  const entries=coefficients.map(c=>{
    const {m,n,jones}=c??{}
    const i=accepted.findIndex(o=>o.m===m && o.n===n)
    check(c && Object.keys(c).every(k=>['m','n','jones'].includes(k)) &&
      i>=0 && !used.has(i) && Array.isArray(jones) && jones.length===2 &&
      jones.every(z=>Array.isArray(z) && z.length===2 && z.every(Number.isFinite)),
      'Use distinct admitted orders with two complex mode coefficients each')
    used.add(i)
    const [x,y,z]=accepted[i].direction
    const phase=2*pi*index/w
    const terms=[x*center[0],y*center[1],Math.abs(z)*d].map(v=>phase*v)
    check(terms.every(v=>Math.abs(v)<1e7),'Unresolved mode propagation phase')
    const phi=terms.reduce((a,b)=>a+b)
    const factor=[Math.cos(phi),Math.sin(phi)]
    jones.forEach(([r,t],u)=>{ projection[2*i+u]=product([r,-t],factor) })
    return {m,n,jones,phase_rad:phi}
  })
  check(Math.abs(norm(projection)-1)<1e-12,'Use unit total mode power over all coefficients')
  const plane_z_nm=side==='front'?planes[0]-d:planes[1]+d
  check(Number.isFinite(plane_z_nm),'Unresolved mode plane')
  const result={outward_nm:d,center_nm:center,plane_z_nm,coefficients:entries,projection}
  if (spec.exposure!==undefined) result.exposure=scan(spec.exposure,accepted,px,py)
  return result
}

// Rectangular shutter centered on the specified receiver location.
// The signed mean phase factor is sinc(pi * relative cycles).
function scan(gate,orders,px,py) {
  const {duration_s:T,velocity_nm_s:v}=gate??{}
  check(gate && Object.keys(gate).every(k=>['duration_s','velocity_nm_s'].includes(k)) &&
    positive(T) && Array.isArray(v) && v.length===2 && v.every(Number.isFinite),
    'Exposure requires positive duration_s and a lateral velocity_nm_s pair')
  const travel_nm=v.map(speed=>speed*T)
  const dx=travel_nm[0]/px,dy=travel_nm[1]/py
  check(travel_nm.every(Number.isFinite) && Math.max(Math.abs(dx),Math.abs(dy))<=1e6,
    'Unresolved exposure travel')
  const beats=[]
  for (let i=0;i<orders.length;i++) for (let j=i+1;j<orders.length;j++) {
    const cycles=(orders[j].m-orders[i].m)*dx+(orders[j].n-orders[i].n)*dy
    const x=pi*cycles
    const factor=cycles===0?1:Number.isInteger(cycles)?0:Math.sin(x)/x
    beats.push({i,j,cycles,factor})
  }
  return {duration_s:T,velocity_nm_s:v,travel_nm,beats}
}

// The rectangle in wavelength and incident tangential momentum maps
// to a parallelogram in each order's transverse momentum plane.
function domainReport(spec,device,gap,receiver) {
  const {wavelength_nm:band,angle_deg:angles}=spec??{}
  const {wavelength_nm:w,angle_deg:angle=0,azimuth_deg:phi=0,period_nm:px,period_y_nm:py=px,
    incident_n:ni=1,substrate_n:ns=1,harmonics:H=1}=device
  const interval=(v,x)=>Array.isArray(v) && v.length===2 && v.every(Number.isFinite) && v[0]<=x && x<=v[1]
  check(receiver?.orders && Object.keys(spec??{}).every(k=>['wavelength_nm','angle_deg'].includes(k)) &&
    interval(band,w) && band[0]>0 && interval(angles,angle) && angles.every(t=>Math.abs(t)<90),
    'Use an aperture and positive band and angle intervals containing the solved point')
  const u=angles.map(t=>ni*Math.sin(t*pi/180)),az=(phi%360)*pi/180
  const c=Math.cos(az),s=Math.sin(az),umax=Math.max(...u.map(Math.abs))
  const reach=Math.max(ni,ns,gap)
  const extent=(period,d)=>Math.max(H,Math.ceil((reach+umax*Math.abs(d))*period/band[0]))
  const mx=extent(px,c),my=extent(py,s)
  check((2*mx+1)*(2*my+1)<=625,'Reduce the spectral span or period for order coverage')
  const orders=[],issues=[]
  for (let m=-mx;m<=mx;m++) for (let n=-my;n<=my;n++) {
    const gx=m/px,gy=n/py
    const point=(t,l)=>({t,l,x:c*t+gx*l,y:s*t+gy*l})
    const corners=[point(u[0],band[0]),point(u[1],band[0]),point(u[1],band[1]),point(u[0],band[1])]
    const edges=[]
    const radial=corners.slice()
    for (let i=0;i<4;i++) {
      const a=corners[i],b=corners[(i+1)%4]
      const dx=b.x-a.x,dy=b.y-a.y,L=Math.hypot(dx,dy)
      if (!L) continue
      const ex=dx/L,ey=dy/L,x0=a.x*ex+a.y*ey,h=a.x*ey-a.y*ex
      const at=x=>{
        const f=Math.max(0,Math.min(1,(x-x0)/L))
        return point(a.t+f*(b.t-a.t),a.l+f*(b.l-a.l))
      }
      // With strictly positive wavelength the origin cannot be
      // interior unless the parallelogram collapses to a line.
      radial.push(at(0))
      edges.push({ex,ey,h,at})
    }
    const rr=radial.map(p=>p.x*p.x+p.y*p.y)
    const min=Math.min(...rr),max=Math.max(...rr)
    check(Number.isFinite(max),'Unresolved domain momentum')
    const retained=Math.abs(m)<=H && Math.abs(n)<=H
    const order={m,n,retained}
    for (const [side,N] of [['front',ni],['gap',gap],['rear',ns]]) {
      const eps=1e-11*Math.max(1,N*N)
      const state=max<N*N-eps?'open':min>N*N+eps?'closed':'cutoff_or_near'
      order[side]=state
      if (state==='cutoff_or_near' || !retained && state==='open')
        issues.push({m,n,side,reason:retained?'cutoff_or_near':'outside_basis'})
    }
    if (!retained && order.front==='closed' && order.rear==='closed' && order.gap==='closed') continue
    // On an entirely propagating patch the cone dot product is
    // concave. Its minimum is at a corner. Its maximum lies on the
    // axis itself or on an edge, including an edge interior.
    if (order[receiver.side]==='open') {
      const N=receiver.index,[ax,ay,az]=receiver.axis
      const candidates=corners.slice()
      for (const {ex,ey,h,at} of edges) {
        const slope=ex*ax+ey*ay
        candidates.push(at(Math.sqrt(Math.max(0,N*N-h*h))*slope/Math.hypot(slope,az)))
      }
      const det=c*gy-s*gx
      if (det!==0) {
        const t=N*(ax*gy-ay*gx)/det,l=N*(ay*c-ax*s)/det
        if (t>=u[0] && t<=u[1] && l>=band[0] && l<=band[1]) candidates.push(point(t,l))
      }
      const events=candidates.map(({x,y,t,l})=>{
        const z=Math.sign(az)*Math.sqrt(Math.max(0,N*N-x*x-y*y))
        const separation=Math.atan2(Math.hypot(ay*z-az*y,az*x-ax*z,ax*y-ay*x),ax*x+ay*y+az*z)
        return {wavelength_nm:l,angle_deg:180/pi*Math.asin(Math.max(-1,Math.min(1,t/ni))),
          margin_rad:receiver.half_angle_rad-separation}
      })
      const cornersOnly=events.slice(0,4).map(e=>e.margin_rad)
      events.sort((a,b)=>a.margin_rad-b.margin_rad)
      const worst=events[0],best=events.at(-1)
      const state=worst.margin_rad>1e-10?'inside':best.margin_rad< -1e-10?'outside':'edge_or_near'
      order.aperture={state,worst,best,corner_margins_rad:cornersOnly}
      if (state==='edge_or_near') issues.push({m,n,side:receiver.side,reason:state})
    }
    orders.push(order)
  }
  return {wavelength_nm:band,angle_deg:angles,azimuth_deg:phi,orders,issues,
    status:issues.length?'unresolved':'stable_order_mask',
    warnings:['geometry_only','fixed_indices','no_amplitude_or_polarization_guarantee']}
}
