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
  return powers=>{
    // Both weights are nonnegative. At the lower sum allocate the
    // fewest possible watts to the heavier channel, and vice versa.
    const i=powers[0]>=powers[1]?0:1,j=1-i
    const value=(v,x)=>powers[j]*v+(powers[i]-powers[j])*x
    const a=value(min,Math.max(low[i],min-high[j]))
    const b=value(max,Math.min(high[i],max-low[j]))
    return [Math.max(0,a-1e-12*(powers[0]+powers[1])),
      Math.min(powers[0]+powers[1],b+1e-12*(powers[0]+powers[1]))]
  }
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

module.exports=function supplier({spectrum,rays,source,summary}) {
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
  return {source,method:'passive_bounds',bands:Object.fromEntries(reports),heat:null}
}
