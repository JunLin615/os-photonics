'use strict'
const solve=require('./conical.cjs')
const {indexAt}=require('./materials.cjs')
const pi=Math.PI
const positive=x=>Number.isFinite(x) && x>0
const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0)
const square=([x,y])=>x*x+y*y
function check(ok,message) {
  if (!ok) throw new RangeError(message)
}

// U+iV = 2 <conj(p) s>. The incident density integrates incoherently.
function project(L,[,Q,U,V]) {
  return ((1+Q)*L[0][0][0]+(1-Q)*L[1][1][0])/2+U*L[0][1][0]-V*L[0][1][1]
}
function power(J,[,Q,U,V]) {
  let value=0
  for (const [p,s] of J) value+=((1+Q)*square(p)+(1-Q)*square(s))/2+
    U*dot(p,s)-V*(p[0]*s[1]-p[1]*s[0])
  return value
}

const nodes=[-0.8611363115940526,-0.3399810435848563,0.3399810435848563,0.8611363115940526]
const weights=[0.34785484513745385,0.6521451548625461,0.6521451548625461,0.34785484513745385]

module.exports=function rayleighband({source,device,spectrum,harmonics=[1,2],atol=1e-3,
  panels=1,stokes=[1,0,0,0],cone}) {
  check(typeof source==='string' && source.trim() && device && positive(atol) &&
    Number.isInteger(panels) && panels>=1 && panels<=16,'Require source, device, positive atol and 1..16 panels')
  check(Array.isArray(harmonics) && harmonics.length===2 &&
    harmonics.every(h=>Number.isInteger(h) && h>=1 && h<=6) && harmonics[0]<harmonics[1],
    'Use two increasing harmonic cutoffs')
  check(Array.isArray(stokes) && stokes.length===4 && stokes.every(Number.isFinite) &&
    stokes[0]===1 && Math.hypot(...stokes.slice(1))<=1+1e-14,'Expected physical unit Stokes vector')
  check(Array.isArray(spectrum) && spectrum.length>=2 && spectrum.length<=64 &&
    spectrum.every((p,i)=>Array.isArray(p) && p.length===2 && positive(p[0]) &&
      Number.isFinite(p[1]) && p[1]>=0 && (!i || p[0]>spectrum[i-1][0])),
    'Use increasing [wavelength_nm,relative power per nm] knots')
  const lo=spectrum[0][0], hi=spectrum.at(-1)[0]
  const area=spectrum.slice(1).reduce((s,[w,y],i)=>s+(w-spectrum[i][0])*(y+spectrum[i][1])/2,0)
  check(positive(area),'Zero or unresolved spectrum integral')
  const {period_nm:P,angle_deg:angle=0,azimuth_deg:az=0,incident_n:n=1,substrate_n:ns=1}=device
  check([P,n,ns].every(positive) && Number.isFinite(angle) && Math.abs(angle)<90 &&
    Number.isFinite(az) && [device.wavelength_nm,device.harmonics,device.nearfield,device.stokes,
      device.cone,device.slices].every(x=>x===undefined) && [undefined,'conical'].includes(device.task),
    'Provide a conical profile with constant real exterior indices')
  const profiles=device.layers===undefined?[device]:device.layers
  check(Array.isArray(profiles) && profiles.length && profiles.length<=32 &&
    (device.layers===undefined || ['fill','thickness_nm','shift_nm','ridge_n','groove_n']
      .every(k=>device[k]===undefined)),'Choose flat profile or layers')
  const [low,H]=harmonics, k=n*Math.sin(angle*pi/180)
  const sx=k*Math.cos((az%360)*pi/180), sy=k*Math.sin((az%360)*pi/180)
  const axis=cone===undefined?[0,0,1]:cone?.axis
  check(Array.isArray(axis) && axis.length===3 && axis.every(Number.isFinite) &&
    Math.abs(Math.hypot(...axis)-1)<1e-12 && axis[2]!==0,'Require unit cone axis on an exterior side')
  const side=axis[2]<0?'R':'T', medium=side==='R'?n:ns
  const na=cone===undefined?ns:cone.na
  check(Number.isFinite(na) && na>=0 && na<=medium,'Invalid cone NA')
  const cosine=Math.sqrt(1-(na/medium)**2)
  const edges=new Set(spectrum.map(p=>p[0])), cutoffs=[], aperture=[]
  for (const layer of profiles) for (const material of [layer.ridge_n,layer.groove_n]) {
    indexAt(material,lo)
    indexAt(material,hi)
    if (material?.samples) for (const [w] of material.samples) if (w>lo && w<hi) edges.add(w)
  }
  function event(list,m,port,x) {
    const w=P*(x-sx)/m
    if (w<lo || w>hi) return
    list.push({m,side:port,wavelength_nm:w})
    edges.add(w)
  }
  // x=sx+m*w/P. Propagation requires x²+sy² < index².
  // The cone edge solves a*x + b*sqrt(radius²-x²) = c.
  for (const [port,index] of [['R',n],['T',ns]]) {
    const r2=index*index-sy*sy
    check(Math.abs(r2-sx*sx)>1e-12,'Stationary grazing zeroth order')
    if (r2<0) continue
    const radius=Math.sqrt(r2)
    check((low+1)*lo/P>Math.abs(sx)+radius+1e-12,'Increase lower harmonic cutoff')
    for (let m=-low;m<=low;m++) if (m) {
      for (const x of new Set([-radius,radius])) event(cutoffs,m,port,x)
      if (port!==side) continue
      const a=axis[0], b=Math.abs(axis[2]), c=medium*cosine-axis[1]*sy
      const den=a*a+b*b, disc=den*r2-c*c
      if (disc<=0) continue
      for (const sign of [-1,1]) {
        const x=(a*c+sign*b*Math.sqrt(disc))/den
        if (c-a*x>0 && Math.abs(x)<radius) event(aperture,m,port,x)
      }
    }
  }
  const bounds=[...edges].sort((a,b)=>a-b)
  const intervals=bounds.length-1
  check(bounds.every((w,i)=>!i || w-bounds[i-1]>1e-11*w),
    'Numerically coincident event or spectral edges')
  const work=profiles.length*((12*panels*intervals+4*cutoffs.length)*(2*H+1)**3+
    (8*panels*intervals+4*cutoffs.length)*(2*low+1)**3)
  check(work<=60000,'Reduce band segments, layers, harmonics or panels')
  const cache=new Map()
  function at(w,h) {
    const id=w+','+h
    if (cache.has(id)) return cache.get(id)
    const layers=profiles.map(l=>({fill:l.fill,shift_nm:l.shift_nm,thickness_nm:l.thickness_nm,
      ridge_n:indexAt(l.ridge_n,w),groove_n:indexAt(l.groove_n,w)}))
    const out=solve({wavelength_nm:w,period_nm:P,incident_n:n,substrate_n:ns,
      angle_deg:angle,azimuth_deg:az,layers,harmonics:h})
    const layer_A=out.layer_loss.map(L=>project(L,stokes))
    const result={R:0,T:0,A:layer_A.reduce((a,b)=>a+b,0),collected:0,layer_A,
      balance:out.balance_norm,orders:[]}
    for (const o of out.orders) {
      const value=power(o.jones,stokes)
      const accepted=o.side===side && dot(o.direction,axis)>=cosine
      result[o.side]+=value
      if (accepted) result.collected+=value
      result.orders.push({m:o.m,side:o.side,power:value,accepted,
        q:Math.abs(o.direction[2])*(o.side==='R'?n:ns)})
    }
    cache.set(id,result)
    return result
  }
  const heads=['R','T','A','collected']
  function integrate(h,count) {
    const average={R:0,T:0,A:0,collected:0,layer_A:profiles.map(()=>0),orders:[]}
    let mass=0, balance=0
    const bins=new Map()
    for (let i=0;i<intervals;i++) {
      const l=bounds[i], r=bounds[i+1], span=r-l
      const j=spectrum.findIndex(([w])=>w>=r)
      const [w0,d0]=spectrum[j-1], [w1,d1]=spectrum[j]
      for (let p=0;p<count;p++) for (let t=0;t<4;t++) {
        // Cubic map flattens both square-root endpoints. The Jacobian
        // times a linear spectral density is a polynomial of degree five.
        const u=(p+(nodes[t]+1)/2)/count
        const w=l+span*u*u*(3-2*u)
        check(w>l && w<r,'Unresolved quadrature point')
        const density=d0+(d1-d0)*(w-w0)/(w1-w0)
        const weight=weights[t]*span*3*u*(1-u)*density/(count*area)
        if (weight===0) continue
        const value=at(w,h)
        mass+=weight
        balance=Math.max(balance,value.balance)
        for (const key of heads) average[key]+=weight*value[key]
        value.layer_A.forEach((a,k)=>{ average.layer_A[k]+=weight*a })
        for (const o of value.orders) {
          const id=o.side+o.m
          if (!bins.has(id)) bins.set(id,{m:o.m,side:o.side,power:0,collected:0,open_weight:0})
          const bin=bins.get(id)
          bin.open_weight+=weight
          bin.power+=weight*o.power
          if (o.accepted) bin.collected+=weight*o.power
        }
      }
    }
    average.orders=[...bins.values()].sort((u,v)=>u.m-v.m || (u.side<v.side?-1:1))
    check(Math.abs(mass-1)<1e-9,'Unresolved spectral normalization')
    return {...average,mass_error:mass-1,max_balance_norm:balance}
  }
  const fine=integrate(H,2*panels)
  function changes(other) {
    const result=Object.fromEntries(heads.map(k=>[k,Math.abs(fine[k]-other[k])]))
    const errors=[...Object.values(result)]
    fine.layer_A.forEach((a,j)=>errors.push(Math.abs(a-other.layer_A[j])))
    fine.orders.forEach((o,j)=>{
      const v=other.orders[j]
      check(o.m===v?.m && o.side===v?.side,'Inconsistent propagating order labels')
      errors.push(Math.abs(o.power-v.power),Math.abs(o.collected-v.collected))
    })
    return {...result,max:Math.max(...errors)}
  }
  const quadrature=changes(integrate(H,panels)), fourier=changes(integrate(low,2*panels))
  for (const edge of cutoffs) {
    const w=edge.wavelength_nm, j=bounds.indexOf(w)
    edge.probes=[]
    for (const sign of [-1,1]) if (bounds[j+sign]!==undefined) {
      const step=Math.min(P*1e-4/Math.abs(edge.m),Math.abs(w-bounds[j+sign])/4)
      for (const factor of [1,0.25]) {
        const x=w+sign*step*factor
        const v=at(x,H), coarse=at(x,low)
        const match=o=>o.m===edge.m && o.side===edge.side
        const o=v.orders.find(match), lower=coarse.orders.find(match)
        const fourier_change=Math.max(Math.abs((o?.power??0)-(lower?.power??0)),
          ...heads.map(k=>Math.abs(v[k]-coarse[k])))
        edge.probes.push({wavelength_nm:x,open:!!o,fourier_change,power:o?.power??0,
          q:o?.q??0,power_over_q:o?o.power/o.q:null,R:v.R,T:v.T,A:v.A})
      }
    }
    edge.status=edge.probes.every(p=>p.fourier_change<=atol)?'sampled':'unresolved'
  }
  const ok=Math.max(quadrature.max,fourier.max,fine.max_balance_norm)<=atol
  return {source,device,spectrum,harmonics,panels,atol,stokes,cone:{axis,na},...fine,
    bounds_nm:bounds,cutoffs,aperture,quadrature,fourier,evaluations:cache.size,
    status:ok?'sampled':'unresolved'}
}
