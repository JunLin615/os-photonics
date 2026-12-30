'use strict'
const check=(ok,msg)=>{if(!ok)throw new RangeError(msg)}
const pols=['s','p','unpolarized']
function key({wavelength_nm:w,angle_deg:a,polarization:p}) {
  check(Number.isFinite(w)&&w>0&&Number.isFinite(a)&&Math.abs(a)<90&&pols.includes(p),
    'Require positive wavelength, signed angle and s, p or unpolarized')
  return w+','+a
}
const empty=()=>[[0,1],[0,1],[0,2]]
// Project four unknown powers onto Xs,Xp. A completion in Y exists
// when the required sum fits below min(Yhi,1-X) added across both
// channels. Expanding both minima gives four linear inequalities.
function project(X,Y) {
  const yl=Math.max(Y[0][0]+Y[1][0],Y[2][0])
  const hi=Y[0][1]+Y[1][1]
  check(yl<=Math.min(Y[2][1],hi)+1e-12,'Inconsistent mean and polarized data')
  const cap=i=>Math.min(X[i][1],1-Y[i][0],1+Y[1-i][1]-yl)
  const low=[X[0][0],X[1][0]],high=[cap(0),cap(1)]
  const min=Math.max(X[2][0],low[0]+low[1])
  const max=Math.min(X[2][1],high[0]+high[1],2-yl)
  check(min<=max+1e-12&&low.every((v,i)=>v<=high[i]+1e-12),'No passive completion')
  const limits=powers=>{
    // Both weights are nonnegative. At the lower sum allocate the
    // fewest possible watts to the heavier channel, and vice versa.
    const i=powers[0]>=powers[1]?0:1,j=1-i
    const value=(v,x)=>powers[j]*v+(powers[i]-powers[j])*x
    const a=value(min,Math.max(low[i],min-high[j]))
    const b=value(max,Math.min(high[i],max-low[j]))
    return [Math.max(0,a-1e-12*(powers[0]+powers[1])),
      Math.min(powers[0]+powers[1],b+1e-12*(powers[0]+powers[1]))]
  }
  limits.vertices=()=>{
    // At fixed sum the extremes are on the lower and upper edges.
    // Their slopes change at the two remaining box corners.
    const points=[]
    for(const v of [min,max,low[0]+high[1],high[0]+low[1]]) {
      if(v<min||v>max)continue
      for(const s of [Math.max(low[0],v-high[1]),Math.min(high[0],v-low[1])])
        points.push([s,v-s])
    }
    check(points.length,'Unresolved response polygon')
    return points
  }
  return limits
}

// Tighten all three facet pairs before adding two response polygons.
// Their planar Minkowski sum uses only the same six outward normals.
// Clip the summed powers at one per polarization via project().
function tight(X) {
  const [s,p,t]=X
  return [[Math.max(s[0],t[0]-p[1]),Math.min(s[1],t[1]-p[0])],
          [Math.max(p[0],t[0]-s[1]),Math.min(p[1],t[1]-s[0])],
          [Math.max(t[0],s[0]+p[0]),Math.min(t[1],s[1]+p[1])]]
}
function missing(R,T) {
  const a=tight(R),b=tight(T)
  const collected=project(a.map((v,i)=>v.map((x,j)=>x+b[i][j])),empty())
  return powers=>{
    const W=powers[0]+powers[1],[lo,hi]=collected(powers)
    return [W-hi,W-lo]
  }
}

// For a positive denominator, N/D <= t exactly when N-tD <= 0.
// The same feasible (s,p) pair enters both bands at a common setting.
function compare(spec,bands,records,reports,summary) {
  const {numerator,denominator,channel}=spec??{}
  check(bands.has(numerator)&&bands.has(denominator)&&['R','T'].includes(channel),
    'Compare named bands for R or T')
  const field=channel==='R'?'reflected_W':'transmitted_W'
  const lower=reports[denominator][field][0]
  const meta={numerator,denominator,channel,denominator_floor_W:lower}
  if(!(lower>1e-10*reports[denominator].incident_W))
    return {...meta,status:'denominator_unresolved',ratio:null}
  const A=bands.get(numerator),B=bands.get(denominator)
  const keys=new Set([...A.keys(),...B.keys()])
  check(keys.size<=4096,'Reduce compared conditions')
  const cells=Array.from(keys,k=>{
    const a=A.get(k),b=B.get(k)
    const {wavelength_nm,angle_deg}=a??b
    const corners=records.get(k)?.[channel].vertices()??[[0,0],[0,1],[1,0],[1,1]]
    const watts=(v,r)=>r?v[0]*r.powers[0]+v[1]*r.powers[1]:0
    const options=corners.map(v=>({sp:v,num_W:watts(v,a),den_W:watts(v,b)}))
    return {wavelength_nm,angle_deg,options}
  })
  const cap=reports[numerator][field][1]/lower
  check(Number.isFinite(cap),'Unresolved ratio scale')
  function extreme(sign) {
    let lo=0,hi=cap
    const witness=[]
    let N,D
    for(let i=0;i<=60;i++) {
      const t=(lo+hi)/2
      N=D=0
      for(const {wavelength_nm,angle_deg,options} of cells) {
        let best=options[0]
        for(const v of options)
          if(sign*(v.num_W-t*v.den_W)>sign*(best.num_W-t*best.den_W))best=v
        if(!summary&&i===60)witness.push({wavelength_nm,angle_deg,...best})
        N+=best.num_W
        D+=best.den_W
      }
      if(N>t*D)lo=t
      else hi=t
    }
    check(D>0&&Number.isFinite(N/D),'No stable denominator witness')
    return {num_W:N,den_W:D,value:N/D,bracket:[lo,hi],...(summary?{}:{witness})}
  }
  const min=extreme(-1),max=extreme(1)
  return {...meta,status:'evaluated',ratio:[min.value,max.value],min,max}
}

function supplier({spectrum,rays,source,summary}) {
  check(['measured','synthetic','fitted'].includes(spectrum.kind)&&spectrum.rows.length,
    'Use imported spectral intervals')
  const records=new Map(),bands=new Map()
  for(const r of spectrum.rows) {
    const k=key(r),i=pols.indexOf(r.polarization),factor=i===2?2:1
    if(!records.has(k))records.set(k,{R:empty(),T:empty()})
    check(r.R!=null||r.T!=null,'Missing coefficient')
    for(const field of ['R','T']) {
      const v=r[field],d=r['abs_error_'+field]
      if(v==null) {
        check(d===undefined,'Error without coefficient')
        continue
      }
      check(Number.isFinite(v)&&Number.isFinite(d)&&d>=0,'Supply explicit absolute error limits')
      const pair=records.get(k)[field][i]
      pair[0]=Math.max(pair[0],(v-d)*factor)
      pair[1]=Math.min(pair[1],(v+d)*factor)
      check(pair[0]<=pair[1],'Contradictory recorded bounds')
    }
  }
  for(const [k,{R,T}] of records) records.set(k,{R:project(R,T),T:project(T,R),U:missing(R,T)})
  for(const r of rays) {
    const k=key(r),{band,power_W:w,polarization:p}=r
    check(typeof band==='string'&&band.trim()&&Number.isFinite(w)&&w>0,'Invalid ray or band')
    if(!bands.has(band)) bands.set(band,new Map())
    const cells=bands.get(band)
    if(!cells.has(k)) cells.set(k,{wavelength_nm:r.wavelength_nm,angle_deg:r.angle_deg,powers:[0,0]})
    const {powers}=cells.get(k)
    if(p==='unpolarized') {powers[0]+=w/2;powers[1]+=w/2}
    else powers[pols.indexOf(p)]+=w
  }
  const reports=[]
  for(const [band,cells] of bands) {
    let incident_W=0,uncovered_W=0
    const reflected_W=[0,0],transmitted_W=[0,0],unaccounted_W=[0,0],channels=[]
    for(const [k,{wavelength_nm,angle_deg,powers}] of cells) {
      const W=powers[0]+powers[1],row=records.get(k)
      incident_W+=W
      if(!row) uncovered_W+=W
      const R=row?row.R(powers):[0,W],T=row?row.T(powers):[0,W]
      const U=row?row.U(powers):[0,W]
      for(let i=0;i<2;i++){
        reflected_W[i]+=R[i]
        transmitted_W[i]+=T[i]
        unaccounted_W[i]+=U[i]
      }
      if(!summary)channels.push({wavelength_nm,angle_deg,incident_sp_W:powers,
        recorded:!!row,reflected_W:R,transmitted_W:T,unaccounted_W:U})
    }
    check(Number.isFinite(incident_W)&&incident_W>0,'Invalid total')
    reports.push([band,{incident_W,uncovered_W,reflected_W,transmitted_W,unaccounted_W,
      transmission_bounds:transmitted_W.map(v=>v/incident_W),
      reflection_bounds:reflected_W.map(v=>v/incident_W),...(summary?{}:{channels})}])
  }
  const out={source,method:'passive_bounds',bands:Object.fromEntries(reports),heat:null}
  if(spectrum.comparison!==undefined)
    out.comparison=compare(spectrum.comparison,bands,records,out.bands,summary)
  return out
}

// A common positive calibration multiplier scales readings AND widths.
// Feasible powers at g can always be scaled down by h/g for 0<h<=g.
// In particular any shared power ratio can be realized at the lowest g.
function calibrated(input) {
  const {spectrum,rays}=input
  const {source,range}=spectrum.common_scale??{}
  check(typeof source==='string'&&source.trim()&&Array.isArray(range)&&range.length===2&&
    range.every(Number.isFinite)&&range[0]>0&&range[0]<=range[1]&&range[1]/range[0]<=100,
    'Expected sourced positive common scale interval, ratio at most 100')
  const [low,high]=range
  check((spectrum.rows.length+rays.length)*new Set(rays.map(r=>r.band)).size<=2048,
    'Reduce calibration table or band count')
  const cache=new Map()
  function at(g,includeRatio=false) {
    if(cache.has(g))return cache.get(g)
    const rows=spectrum.rows.map(r=>{
      const v={...r}
      for(const key of ['R','T','abs_error_R','abs_error_T'])if(r[key]!=null) {
        check(Number.isFinite(r[key])&&Number.isFinite(g*r[key]),'Invalid scaled reading')
        v[key]=g*r[key]
      }
      return v
    })
    const table={...spectrum,rows}
    if(!includeRatio)delete table.comparison
    const result=supplier({...input,spectrum:table,summary:true})
    cache.set(g,result)
    return result
  }
  const base=at(low,true)
  function feasible(g) {
    try {at(g);return true}
    catch(e) {
      if(e instanceof RangeError&&['Contradictory recorded bounds','No passive completion',
        'Inconsistent mean and polarized data'].includes(e.message))return false
      throw e
    }
  }
  let last=high,cap=high
  if(!feasible(high)){
    last=low
    for(let i=0;i<48;i++){
      const mid=(last+cap)/2
      if(feasible(mid))last=mid
      else cap=mid
    }
  }
  const reports=[]
  for(const [name,b] of Object.entries(base.bands)){
    const W=b.incident_W
    // A linear maximum over a slice of a convex polytope is concave
    // in the slice coordinate. Include the uncollected complement.
    function peak(field) {
      const value=g=>{
        const r=at(g).bands[name][field]
        return field==='unaccounted_W'?W-r[0]:r[1]
      }
      let a=low,z=last
      for(let i=0;i<64&&z-a>1e-11*low;i++){
        const h=(z-a)/3
        if(value(a+h)<value(z-h))a+=h
        else z-=h
      }
      const g=value(a)>value(z)?a:z
      const power=value(g)
      // Scaling down bounds any remaining increase. Include the
      // unresolved sliver at the upper feasibility edge as well.
      const bound=Math.min(W,Math.max(value(a)*(z/a),value(last)*(cap/last))+2e-11*W)
      return {scale:g,power_W:power,upper_W:bound}
    }
    const R=peak('reflected_W'),T=peak('transmitted_W'),C=peak('unaccounted_W')
    const reflected_W=[b.reflected_W[0],R.upper_W],transmitted_W=[b.transmitted_W[0],T.upper_W]
    reports.push([name,{...b,reflected_W,transmitted_W,unaccounted_W:[W-C.upper_W,b.unaccounted_W[1]],
      reflection_bounds:reflected_W.map(x=>x/W),transmission_bounds:transmitted_W.map(x=>x/W),
      peaks:{reflected:R,transmitted:T,collected:C}}])
  }
  return {...base,method:'common_scale',bands:Object.fromEntries(reports),
    calibration:{source,range,feasible_upper:[last,cap],ratio_scale:low,evaluations:cache.size}}
}
module.exports=input=>input.spectrum.common_scale===undefined?supplier(input):calibrated(input)
