'use strict'
const configure=require('./stackdisk.cjs')
const indexAt=require('./materials.cjs').indexAt
const check=(ok,s)=>{ if (!ok) throw new RangeError(s) }
const pi=Math.PI

// Match opposite signed sensitivity in disjoint amounts. Any matching
// is conservative. Short distances first need not maximize the gain.
function spatialGain(rows,channels,i,radius,slope){
  if(!radius)return 0
  const values=rows.map(r=>r.fraction*r.signed[i]),edges=[]
  for(let a=0;a<rows.length;a++)if(values[a]>0)
    for(let b=0;b<rows.length;b++)if(values[b]<0){
      const p=channels[a],q=channels[b]
      const span=Math.hypot(p.xy_mm[0]-q.xy_mm[0],p.xy_mm[1]-q.xy_mm[1])+
        (p.radius_mm??0)+(q.radius_mm??0)
      const credit=2-slope*span/radius
      if(credit>0)edges.push({a,b,credit})
    }
  let gain=0
  for(const {a,b,credit} of edges.sort((p,q)=>q.credit-p.credit)){
    const amount=Math.min(values[a],-values[b])
    gain+=amount*credit
    values[a]-=amount
    values[b]+=amount
  }
  return gain
}

// One specimen across a finite, incoherent angular mixture. Integrate
// each spectrum on its own mesh before combining layer coefficients.
function allocate(s,p,limits){
  // Both meshes start at the same wavelength and carry identical
  // nonnegative spectral measures. Overlay them in cumulative mass.
  const bins=[]
  let i=0,j=0,u=0,v=0,mass=0
  while(i<s.intervals.length&&j<p.intervals.length){
    const a=s.intervals[i],b=p.intervals[j]
    const left=a.weight-u,right=b.weight-v,w=Math.min(left,right)
    if(w>0){
      bins.push({s:a,p:b,w})
      mass+=w
    }
    if(left<=right){i++;u=0}else u+=w
    if(right<=left){j++;v=0}else v+=w
  }
  check(Math.abs(1-mass)<1e-9,'Inconsistent spectral measures')
  function extremum(key,sign){
    const cost=z=>sign*(z.p[key]-z.s[key])
    bins.sort((a,b)=>cost(a)-cost(b))
    let x=0,result=0
    for(const z of bins){
      const available=cost(z)<0?limits[1]:limits[0]
      const w=z.w/mass,t=Math.min(w,Math.max(0,available-x))
      x+=t
      result+=(w-t)*z.s[key]+t*z.p[key]
    }
    return {fraction:x,value:result}
  }
  const lo=extremum('min',1),hi=extremum('max',-1)
  const pad=2*Math.abs(1-mass)+1e-10
  const mean_T=[Math.max(0,lo.value-pad),Math.min(1,hi.value+pad)]
  // A compact dual certificate for later split intervals. At fixed
  // multiplier m, bound T - m*f by the per-bin min or max.
  const split_support=Array.from({length:33},(_,i)=>{
    const m=i/16-1
    let lower=-pad,upper=pad
    for(const z of bins){
      lower+=z.w/mass*Math.min(z.s.min,z.p.min-m)
      upper+=z.w/mass*Math.max(z.s.max,z.p.max-m)
    }
    return [m,lower,upper]
  })
  return {mean_T,split_support,extremal_fractions:[lo.fraction,hi.fraction],bins:bins.length}
}

// The p fraction may vary arbitrarily with wavelength, but the
// integrated split is constrained in the same unfiltered measure.
function spectralSplit(input){
  const limits=input.p_measure_fraction
  check(input.channels===undefined&&input.polarization===undefined&&
    input.layer_slope_nm_per_mm===undefined&&Array.isArray(limits)&&limits.length===2&&
    limits.every(Number.isFinite)&&0<=limits[0]&&limits[0]<=limits[1]&&limits[1]<=1,
    'Expected one angular range and ordered p measure bounds')
  const edges=input.p_probe_edges_nm??[]
  check(Array.isArray(edges)&&edges.length<=255&&edges.every((x,k)=>Number.isFinite(x)&&
    x>(k?edges[k-1]:input.range_nm[0])&&x<input.range_nm[1]),'Expected increasing interior split edges')
  const [s,p]=['s','p'].map(polarization=>single({...input,polarization},false,edges))
  const allocation=allocate(s,p,limits)
  const {mean_T}=allocation
  const windows=[]
  if(edges.length){
    const cuts=[input.range_nm[0],...edges,input.range_nm[1]]
    const groups=[s,p].map(row=>{
      const lists=cuts.slice(1).map(()=>[])
      let k=0
      for(const x of row.intervals){
        while(x.range_nm[0]>=cuts[k+1])k++
        lists[k].push(x)
      }
      return lists
    })
    for(let k=0;k<cuts.length-1;k++){
      const [a,b]=groups.map(g=>{
        const weight=g[k].reduce((t,r)=>t+r.weight,0)
        return {weight,intervals:g[k].map(r=>({...r,weight:weight?r.weight/weight:0}))}
      })
      check(Math.abs(a.weight-b.weight)<1e-10,'Window measures differ')
      if(a.weight>0){
        const {mean_T,split_support}=allocate(a,b,limits)
        windows.push({range_nm:cuts.slice(k,k+2),weight:a.weight,split_support,
          if_local_fraction_T:mean_T})
      }
    }
  }
  const constant_split_T=[Math.min(...limits.map(x=>(1-x)*s.mean_T[0]+x*p.mean_T[0])),
                          Math.max(...limits.map(x=>(1-x)*s.mean_T[1]+x*p.mean_T[1]))]
  const rate=s.unfiltered_e_s
  return {method:s.method,measure:s.measure,p_measure_fraction:limits,constant_split_T,...allocation,windows,polarized:{s,p},
    ...(rate===undefined?{}:{incident_W:s.incident_W,unfiltered_e_s:rate,transmitted_e_s:mean_T.map(x=>rate*x)}),
    status:mean_T[1]-mean_T[0]<=(input.tolerance??.02)?'bounded':'unresolved'}
}

module.exports=function bandbound(input) {
  const {quantity='T'}=input
  const cuts=input.layer_span
  if(cuts!==undefined)check(quantity==='A'&&Array.isArray(cuts)&&cuts.length===2&&
    cuts.every(Number.isInteger)&&0<=cuts[0]&&cuts[0]<cuts[1]&&cuts[1]<=input.stack.layers.length,
    'Use a nonempty zero-based half-open layer span with quantity A')
  if(quantity==='T')return integrateBeam(input)
  check(['A','R'].includes(quantity)&&input.method==='taylor'&&input.p_measure_fraction===undefined,
    'Reflection and absorption require Taylor mode with specified polarizations')
  check(quantity!=='A'||input.receiver===undefined,'Use incident power weights for absorption')
  function label(row){
    const {mean_T,midpoint_T,transmitted_e_s,channels,...rest}=row
    return {...rest,quantity,...(cuts?{layer_span:cuts}:{}),['mean_'+quantity]:mean_T,['midpoint_'+quantity]:midpoint_T,
      ...(transmitted_e_s?{reflected_e_s:transmitted_e_s}:{}),
      ...(channels?{channels:channels.map(label)}:{})}
  }
  return label(integrateBeam(input))
}

function integrateBeam(input) {
  if(input.p_measure_fraction!==undefined)return spectralSplit(input)
  check(input.p_probe_edges_nm===undefined,'Window probes require p_measure_fraction')
  const slopes=input.layer_slope_nm_per_mm
  const spatial=slopes!==undefined
  if(input.channels===undefined){
    check(!spatial,'Slopes require channels')
    return single(input)
  }
  const {channels,method,max_intervals=1024}=input
  check((method==='affine'||method==='taylor'&&!spatial)&&input.angle_deg===undefined&&input.angle_range_deg===undefined&&
    input.polarization===undefined&&Array.isArray(channels)&&channels.length>0&&
    channels.length<=32&&channels.length*max_intervals<=32768,
    'Supply affine or nonspatial Taylor channels instead of a single angle and polarization')
  const allowed=['weight','angle_deg','angle_range_deg','polarization']
  const radii=input.layer_radius_nm?.slice()
  if(spatial){
    check(Array.isArray(slopes)&&Array.isArray(radii)&&slopes.length===radii.length&&
      slopes.every(s=>Number.isFinite(s)&&s>=0),'Expected one residual slope bound per coating layer')
    allowed.push('xy_mm','radius_mm')
  }
  const weight=channels.reduce((s,c)=>{
    check(Number.isFinite(c.weight)&&c.weight>0&&Number.isFinite(c.angle_deg)&&
      Object.keys(c).every(k=>allowed.includes(k)),
      'Invalid beam channel')
    if(spatial)check(Array.isArray(c.xy_mm)&&c.xy_mm.length===2&&c.xy_mm.every(Number.isFinite)&&
      (c.radius_mm===undefined||Number.isFinite(c.radius_mm)&&c.radius_mm>=0),'Invalid footprint')
    return s+c.weight
  },0)
  check(Number.isFinite(weight),'Invalid total weight')
  const rows=channels.map(c=>{
    const r=single({...input,...c},true)
    return {fraction:c.weight/weight,...r,...(spatial?{xy_mm:c.xy_mm,radius_mm:c.radius_mm??0}:{})}
  })
  const mix=fn=>rows.reduce((s,r)=>s+r.fraction*fn(r),0)
  const independent=mix(r=>r.mean_T[0]),independentUpper=mix(r=>r.mean_T[1])
  let upper=independentUpper
  const limits=spatial?slopes.slice():[]
  if(spatial&&input.stack.substrate_thickness_nm!==undefined){
    const at=input.stack.layers?.length??0
    radii.splice(at,0,0)
    limits.splice(at,0,0)
  }
  let gain=0
  if(method==="taylor"){
    const center=mix(r=>r.jet.center)
    const spread=mix(r=>r.jet.radius)+Math.abs(mix(r=>r.jet.drift))
    gain=center-spread-independent
    upper=Math.min(upper,center+spread+1e-11)
  }else for(let i=0;i<rows[0].signed.length;i++){
    gain+=spatial?spatialGain(rows,channels,i,radii[i],limits[i]):mix(r=>Math.abs(r.signed[i]))-Math.abs(mix(r=>r.signed[i]))
  }
  gain=Math.max(0,gain-1e-11)
  const lower=independent+gain
  check(lower<=upper,'Inconsistent shared bounds')
  const rate=rows[0].unfiltered_e_s,incident_W=rows[0].incident_W
  for(const r of rows){
    delete r.signed
    delete r.jet
    if(rate!==undefined){
      r.unfiltered_e_s*=r.fraction
      r.incident_W*=r.fraction
      r.transmitted_e_s=r.transmitted_e_s.map(x=>x*r.fraction)
    }
  }
  return {method,layer_slope_nm_per_mm:slopes,measure:rows[0].measure,channels:rows,mean_T:[lower,upper],
    independent_lower:independent,independent_upper:independentUpper,channel_gain:gain,midpoint_T:mix(r=>r.midpoint_T),
    ...(rate===undefined?{}:{incident_W,unfiltered_e_s:rate,transmitted_e_s:[rate*lower,rate*upper]}),
    status:upper-lower<=(input.tolerance??.02)?'bounded':'unresolved'}
}

function single({stack,quantity="T",layer_span,index_error,range_nm,angle_deg=0,polarization,
  angle_range_deg,scale_range,layer_radius_nm,receiver,response_weight,method="reflection",tolerance=0.02,max_intervals=1024},combined=false,edges=[]) {
  check(Array.isArray(range_nm) && range_nm.length===2 && range_nm.every(Number.isFinite)
    && range_nm[0]>0 && range_nm[0]<range_nm[1],'Expected increasing wavelength range')
  check(['s','p'].includes(polarization) && Number.isFinite(angle_deg) && Math.abs(angle_deg)<90,
    'Invalid angle or polarization')
  check(Number.isInteger(max_intervals) && max_intervals>=1 && max_intervals<=16384 &&
    Number.isFinite(tolerance) && tolerance>0 && tolerance<=1,'Invalid budget or tolerance')
  stack=require("./materials.cjs").prepareStack(stack)
  const {media,thickness,solve,bounds}=configure(stack,method==="affine"?require("./affine.cjs"):undefined)
  check(method==='affine'||method==='reflection'||method==='transmission'||method==='taylor','Unknown enclosure method')
  const taylor=method==='taylor'
  const direct=taylor||method==='transmission'
  if (direct) check(stack.substrate_thickness_nm===undefined,'Direct disks exclude a rear face')
  const varied=angle_range_deg!==undefined||scale_range!==undefined||layer_radius_nm!==undefined
  check(!direct||!varied||taylor,'Unsupported parameter ranges for direct disks')
  const ordered=p=>Array.isArray(p)&&p.length===2&&p.every(Number.isFinite)&&p[0]<=p[1]
  const angles=angle_range_deg===undefined?[angle_deg,angle_deg]:angle_range_deg
  const factors=scale_range===undefined?[1,1]:scale_range
  check(ordered(angles)&&angles[0]>-90&&angles[1]<90&&angles[0]<=angle_deg&&angle_deg<=angles[1],
    'Include the sample angle within the angular range')
  check(ordered(factors)&&factors[0]>0,'Expected ordered positive scales')
  const scale=(factors[0]+factors[1])/2
  const scaled=layers=>layers.map(l=>({...l,thickness_nm:l.thickness_nm*scale}))
  const sampleStack=scale===1?stack:{...stack,layers:scaled(stack.layers??[]),
    ...(stack.back_layers?{back_layers:scaled(stack.back_layers)}:{})}
  const coatings=[...stack.layers??[],...stack.back_layers??[]]
  const radii=layer_radius_nm===undefined?coatings.map(()=>0):layer_radius_nm
  check(Array.isArray(radii)&&radii.length===coatings.length&&
    coatings.every((l,i)=>Number.isFinite(radii[i])&&radii[i]>=0&&radii[i]<=l.thickness_nm*factors[0]),
    'Expected additive radii for front and rear layers')
  const radius=radii.slice()
  if(stack.substrate_thickness_nm!==undefined) radius.splice(stack.layers?.length??0,0,0)
  if(index_error!==undefined){
    check(taylor&&typeof index_error?.source==="string"&&index_error.source.trim()&&
      Object.keys(index_error).every(k=>["source","radii_nk"].includes(k))&&
      Array.isArray(index_error.radii_nk)&&index_error.radii_nk.length===thickness.length&&
      index_error.radii_nk.every(row=>Array.isArray(row)&&row.length===2&&
        row.every(v=>Number.isFinite(v)&&v>=0)),
      'Taylor index_error needs source and a nonnegative [dn,dk] per film')
  }
  const enclose=direct && (taylor?require('./taylordisk.cjs'):require('./transdisk.cjs'))(media,thickness,angle_deg,polarization,factors,radius,quantity,layer_span,angles,index_error?.radii_nk)
  check((thickness.length+1)*max_intervals<=1e6,'Band budget exceeded')
  const [start,end]=range_nm, span=end-start
  const knots=new Set([...range_nm,...edges])
  for (const m of media) {
    check(direct || !m?.model,'Use constants or piecewise linear optical tables')
    indexAt(m,start)
    indexAt(m,end)
    for (const [w] of m?.samples??[]) if (w>start && w<end) knots.add(w)
  }
  // Optional source and detector have independent wavelength grids.
  // The weight in electrons/s/nm is cubic between adjacent union knots.
  function curve(record,ceiling) {
    const {source,rows}=record??{}
    check(typeof source==='string' && source.trim() && Array.isArray(rows) && rows.length>=2 &&
      rows.every((p,i)=>Array.isArray(p) && p.length===2 && p.every(Number.isFinite) &&
        p[0]>0 && p[1]>=0 && p[1]<=ceiling && (!i || p[0]>rows[i-1][0])) &&
      rows[0][0]<=start && rows.at(-1)[0]>=end,'Invalid or incomplete receiver curve')
    for (const [w] of rows) if (w>start && w<end) knots.add(w)
    return w=>{
      let i=0,j=rows.length-1
      while (j-i>1) {
        const m=Math.floor((i+j)/2)
        if (w<rows[m][0]) j=m
        else i=m
      }
      const t=(w-rows[i][0])/(rows[j][0]-rows[i][0])
      return (1-t)*rows[i][1]+t*rows[j][1]
    }
  }
  const active=receiver!==undefined,weighted=response_weight!==undefined
  if(weighted)check(!active&&response_weight&&
    Object.keys(response_weight).every(k=>["source","rows"].includes(k))&&
    response_weight.rows?.[0]?.[0]===start&&response_weight.rows.at(-1)?.[0]===end,
    "Use an exact effective profile over its entire support without detector reweighting")
  const shape=weighted&&curve(response_weight,Infinity)
  const power=active && curve(receiver?.power_W_nm,Infinity)
  const qe=active && curve(receiver?.quantum_efficiency,1)
  function integrate(a,b,fn) {
    const h=(b-a)/2, mid=a+h
    return h*(fn(mid-h/Math.sqrt(3))+fn(mid+h/Math.sqrt(3)))
  }
  const rate=w=>power(w)*qe(w)*w*1e-9/(6.62607015e-34*299792458)
  const axis=[...knots].sort((a,b)=>a-b)
  check(axis.length-1<=max_intervals,'Include all material knots in the budget')
  const integrated=fn=>axis.slice(1).reduce((sum,b,i)=>sum+integrate(axis[i],b,fn),0)
  const totalWeight=weighted?integrated(shape):span
  check(Number.isFinite(totalWeight)&&totalWeight>0,"Empty or nonfinite spectral weight")
  const incident_W=active ? integrated(power) : span
  const unfiltered_e_s=active ? integrated(rate) : span
  check([incident_W,unfiltered_e_s].every(v=>Number.isFinite(v) && v>0),
    'Expected finite positive power and unfiltered response')
  const cache=new Map()
  const quick=!direct&&quantity==='T'&&!layer_span&&
    require('./samplepower.cjs')(sampleStack,angle_deg,polarization)
  function at(w) {
    if (cache.has(w)) return cache.get(w)
    const n=media.map((m,i)=>{
      const [v,k]=indexAt(m,w)
      if(index_error&&i>0&&i<media.length-1)
        check(v>index_error.radii_nk[i-1][0],'Index uncertainty reaches zero real index')
      check(direct || (k===0 && v>=0.001 && v<=1000),'Expected transparent indices')
      return v
    })
    const response=(quick&&quick(n,w))||solve({...sampleStack,wavelength_nm:w,angle_deg,polarization})
    check(Math.abs(response.balance_error)<1e-8,'Film balance error')
    const data={n,T:layer_span?response.fields.slice(...layer_span).reduce((s,l)=>s+l.A,0):response[quantity]}
    cache.set(w,data)
    return data
  }
  const sins=angles.map(v=>Math.abs(Math.sin(v*pi/180)))
  const sine0=angles[0]*angles[1]<=0?0:Math.min(...sins),sine1=Math.max(...sins)
  function interval(a,b) {
    const left=at(a), right=at(b), mid=a+(b-a)/2
    const lo=left.n.map((v,i)=>Math.min(v,right.n[i]))
    const hi=left.n.map((v,i)=>Math.max(v,right.n[i]))
    const sx0=sine0*lo[0], sx1=sine1*hi[0]
    const q0=lo.map(v=>Math.sqrt((v-sx1)*(v+sx1)))
    const q1=hi.map(v=>Math.sqrt((v-sx0)*(v+sx0)))
    // Use extrema of n independently, even for two correlated tables.
    let min=0,max=1,shared
    let average
    if(taylor){
      const {center,slope,drift,angular,radius:rest}=enclose(a,b)
      const radius=rest+Math.abs(drift)+Math.abs(angular)
      min=Math.max(0,center-Math.abs(slope)-radius)
      max=Math.min(1,center+Math.abs(slope)+radius)
      // Integrate the shared linear term against the cubic spectral
      // measure using a positive three-node Gauss rule.
      const u=Math.sqrt(.6),d=u*(b-a)/2
      const density=active?rate:weighted?shape:()=>1
      const l=5*density(mid-d),m=8*density(mid),r=5*density(mid+d)
      const value=center+slope*(l+m+r?u*(r-l)/(l+m+r):0)
      shared={value,drift,angular,rest}
      average=[Math.max(min,value-radius),Math.min(max,value+radius)]
      check(average[0]<=average[1],"Unresolved Taylor average")
    }else if (direct) {
      const limits=enclose(a,b)
      min=limits[0]
      max=limits[1]
    } else if (q0.every((q,j)=>q>1e-5*hi[j])) {
      const yl=lo.map((v,i)=>Math.log(polarization==='s'?q0[i]:v*v/q1[i]))
      const yh=hi.map((v,i)=>Math.log(polarization==='s'?q1[i]:v*v/q0[i]))
      const interfaces=lo.slice(1).map((_,i)=>[(yl[i]-yh[i+1])/2,(yh[i]-yl[i+1])/2])
      if(method==='affine') {
        // For fixed indices log(Yi/Yj) is monotone in transverse
        // momentum squared. At fixed momentum p admittance can also
        // attain a minimum at n=sqrt(2)*sx.
        const endpoints=[sx0,sx1].map(sx=>lo.map((v,i)=>{
          const y=n=>Math.log(polarization==='s'?Math.sqrt((n-sx)*(n+sx)):
            n*n/Math.sqrt((n-sx)*(n+sx)))
          const a=y(v),b=y(hi[i]),critical=Math.SQRT2*sx
          return [polarization==='p'&&v<critical&&critical<hi[i]?y(critical):Math.min(a,b),Math.max(a,b)]
        }))
        interfaces.forEach((range,i)=>{
          range[0]=Math.min(...endpoints.map(s=>(s[i][0]-s[i+1][1])/2))
          range[1]=Math.max(...endpoints.map(s=>(s[i][1]-s[i+1][0])/2))
        })
      }
      const phases=thickness.map((d,i)=>[
        4*pi*(d*factors[0]-radius[i])*q0[i+1]/b,4*pi*(d*factors[1]+radius[i])*q1[i+1]/a,
        4*pi*radius[i]*q0[i+1]/b,
        2*pi*Math.max(0,d-radius[i]/factors[0])*q0[i+1]*(factors[1]/a-factors[0]/b)])
      const range=bounds(interfaces,phases)
      shared=range.shared
      const [r0,r1]=range
      min=1-r1
      max=1-r0
    }
    const sample=at(mid).T
    check([left.T,right.T,sample].every(t=>t>=min-1e-9 && t<=max+1e-9),'Inconsistent band enclosure')
    return {shared,...(taylor?{average}:{}),range_nm:[a,b],min,max,sample,weight:active ? integrate(a,b,rate)/unfiltered_e_s : weighted?integrate(a,b,shape)/totalWeight:(b-a)/span}
  }
  let leaves=axis.slice(1).map((v,i)=>interval(axis[i],v))
  let lower,upper,midpoint,shared_gain,signed,jet
  for (;;) {
    const sum=key=>leaves.reduce((s,c)=>s+c.weight*c[key],0)
    lower=taylor?leaves.reduce((s,c)=>s+c.weight*c.average[0],0):sum('min')
    shared_gain=0
    if(method==='affine') {
      signed=thickness.map(()=>0)
      let support=0
      for(const row of leaves) row.shared?.forEach((v,i)=>{
        signed[i]+=row.weight*v
        support+=row.weight*Math.abs(v)
      })
      shared_gain=Math.max(0,support-signed.reduce((s,v)=>s+Math.abs(v),0)-1e-12)
      lower+=shared_gain
    }
    upper=taylor?leaves.reduce((s,c)=>s+c.weight*c.average[1],0):sum('max')
    if(taylor&&(combined||angles[0]!==angles[1]||factors[0]!==factors[1])){
      // One manufactured part has a single scale throughout the spectrum.
      // Combine signed coefficients before taking absolute values. Clipping
      // is nonlinear, so intersect with the passive estimate only afterwards.
      const total=k=>leaves.reduce((s,c)=>s+c.weight*c.shared[k],0)
      jet={center:total('value'),drift:total('drift'),radius:total('rest')+Math.abs(total('angular'))+1e-12}
      const center=jet.center,spread=Math.abs(jet.drift)+jet.radius
      lower=Math.max(lower,center-spread)
      upper=Math.min(upper,center+spread)
      check(lower<=upper,'Inconsistent common scale bounds')
    }
    midpoint=sum('sample')
    if (upper-lower<=tolerance || leaves.length===max_intervals) break
    const cost=r=>r.weight*(taylor?r.average[1]-r.average[0]:r.max-r.min)
    leaves.sort((a,b)=>cost(b)-cost(a))
    const count=Math.min(max_intervals-leaves.length,Math.ceil(leaves.length/2))
    const next=leaves.slice(count)
    for (const r of leaves.slice(0,count)) {
      const [a,b]=r.range_nm, mid=a+(b-a)/2
      if (!(a<mid && mid<b)) next.push(r)
      else next.push(interval(a,mid),interval(mid,b))
    }
    if (next.length===leaves.length) break
    leaves=next
  }
  leaves.sort((a,b)=>a.range_nm[0]-b.range_nm[0])
  for(const row of leaves) delete row.shared
  const response=active ? {receiver,incident_W,unfiltered_e_s,
    transmitted_e_s:[lower*unfiltered_e_s,upper*unfiltered_e_s]} : {}
  return {...response,...(index_error?{index_error}:{}),...(combined?{signed,jet}:{}),...(method==="affine"?{shared_gain,layer_coefficients:signed}:{}),...(varied?{angle_range_deg:angles,scale_range:factors,layer_radius_nm:radii,sample_scale:scale}:{}),method,measure:active?'photoelectrons':weighted?'effective_response':'uniform_nm',
    ...(weighted?{response_weight}:{}),
    angle_deg,polarization,range_nm,tolerance,mean_T:[lower,upper],
    midpoint_T:midpoint,evaluations:cache.size,intervals:leaves,
    status:upper-lower<=tolerance?'bounded':'unresolved'}
}
