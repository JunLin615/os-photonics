'use strict'
const ports=require('./crossedports.cjs')
const circuit=require('./circuit.cjs')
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
module.exports=function crossedgap({source,device,gap_nm:d,gap_n:g=1,atol,incident=[],evanescent_min}) {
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
  if (evanescent_min!==undefined) {
    const trial=ports({source,device:{...complete,gap_min_amplitude:evanescent_min},incident})
    const retained=closed.filter(o=>evanescent_min<1 && o.amplitude>=evanescent_min*(1-1e-12))
    const error=trial.S.map((row,i)=>row.map((z,j)=>difference(z,full.S[i][j])))
    const error_frobenius=norm(error.flat())
    const output_error_sqrt_W=norm(trial.outgoing.map((z,i)=>difference(z,full.outgoing[i])))
    info.evanescent={evanescent_min,retained,closed_count:closed.length,S:trial.S,
      outgoing:trial.outgoing,deficit_W:trial.deficit_W,error_frobenius,output_error_sqrt_W,
      reciprocity_error:trial.reciprocity_error,passive:trial.passive_at_1e_8,
      status:error_frobenius<=atol && trial.passive_at_1e_8 && full.passive_at_1e_8?
        'within_tolerance':'unresolved'}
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
