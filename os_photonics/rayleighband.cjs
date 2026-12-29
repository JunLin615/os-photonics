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
// Embedded Gauss 3 / Kronrod 7. The three common nodes reuse fields.
const radialNodes=[-0.9604912687080203,-0.7745966692414834,-0.43424374934680256,0,
  0.43424374934680256,0.7745966692414834,0.9604912687080203]
const radialWeights=[0.10465622602646726,0.26848808986833344,0.4013974147759622,
  0.45091653865847414,0.4013974147759622,0.26848808986833344,0.10465622602646726]
const embedded=[0,5/9,0,8/9,0,5/9,0]
const weights=[0.34785484513745385,0.6521451548625461,0.6521451548625461,0.34785484513745385]

module.exports=function rayleighband({source,device,spectrum,harmonics=[1,2],atol=1e-3,
  panels=1,stokes=[1,0,0,0],cone,lines,divergence,receiver_harmonics}) {
  check(typeof source==='string' && source.trim() && device && positive(atol) &&
    Number.isInteger(panels) && panels>=1 && panels<=16,'Require source, device, positive atol and 1..16 panels')
  check(Array.isArray(harmonics) && harmonics.length===2 &&
    harmonics.every(h=>Number.isInteger(h) && h>=(lines===undefined?1:0) && h<=6) && harmonics[0]<harmonics[1],
    'Use two increasing harmonic cutoffs')
  check(Array.isArray(stokes) && stokes.length===4 && stokes.every(Number.isFinite) &&
    stokes[0]===1 && Math.hypot(...stokes.slice(1))<=1+1e-14,'Expected physical unit Stokes vector')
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
  check(receiver_harmonics===undefined || (lines!==undefined &&
    Array.isArray(receiver_harmonics) && receiver_harmonics.length===2 &&
    receiver_harmonics.every(h=>Number.isInteger(h) && h>H && h<=12) &&
    receiver_harmonics[1]>receiver_harmonics[0]),
    'receiver_harmonics requires lines and two increasing cutoffs above the base through 12')
  if (lines!==undefined || divergence!==undefined) {
    check(spectrum===undefined,'Choose spectrum or lines with divergence')
    return angular({source,device,profiles,harmonics,atol,panels,stokes,lines,divergence,receiver_harmonics,
      axis,side,na,n,ns,P,angle,az,medium})
  }
  check(Array.isArray(spectrum) && spectrum.length>=2 && spectrum.length<=64 &&
    spectrum.every((p,i)=>Array.isArray(p) && p.length===2 && positive(p[0]) &&
      Number.isFinite(p[1]) && p[1]>=0 && (!i || p[0]>spectrum[i-1][0])),
    'Use increasing [wavelength_nm,relative power per nm] knots')
  const lo=spectrum[0][0], hi=spectrum.at(-1)[0]
  const area=spectrum.slice(1).reduce((s,[w,y],i)=>s+(w-spectrum[i][0])*(y+spectrum[i][1])/2,0)
  check(positive(area),'Zero or unresolved spectrum integral')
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

// Independently weighted lines, uniform incident power per solid angle
// over a normal circular cone. The receiver axis is fixed in the laboratory.
function angular({source,device,profiles,harmonics,atol,panels,stokes,lines,divergence,receiver_harmonics,
  axis,side,na,n,ns,P,angle,az,medium}) {
  const {half_angle_deg:half,azimuths:M=4}=divergence??{}
  check(divergence && Object.keys(divergence).every(k=>['half_angle_deg','azimuths'].includes(k)) &&
    angle===0 && az===0 &&
    positive(half) && half<90 && Number.isInteger(M) && M>=2 && M<=32 && M%2===0,
    'Use normal incidence, 0 < half_angle_deg < 90 and even azimuths 2..32')
  check(Array.isArray(lines) && lines.length>=1 && lines.length<=16 &&
    lines.every(v=>Array.isArray(v) && v.length===2 && v.every(positive)),
    'Use 1..16 positive [wavelength_nm,relative power] lines')
  const total=lines.reduce((sum,v)=>sum+v[1],0)
  check(positive(total),'Unresolved line weight')
  const [low,H]=harmonics, halfRad=half*pi/180
  const extent=2*Math.sin(halfRad/2)**2, limit=n*Math.sin(halfRad)
  const transverse=Math.hypot(axis[0],axis[1]), axial=Math.abs(axis[2])
  const tilt=Math.atan2(transverse,axial), beta=Math.asin(na/medium)
  const cosine=Math.cos(beta)
  const flat=profiles.every(p=>p.fill===0 || p.fill===1) &&
    lines.every(([w])=>w/P>limit+Math.max(n,ns)+1e-12)
  let work=0, evaluations=0
  const heads=['R','T','A','collected','missed','above_critical_R','above_critical_T']
  function empty() {
    return {R:0,T:0,A:0,collected:0,missed:0,above_critical_R:0,above_critical_T:0,mass:0,max_balance_norm:0,
      layer_A:profiles.map(()=>0),orders:new Map()}
  }
  function order(out,o) {
    const id=o.side+o.m
    if (!out.orders.has(id)) out.orders.set(id,{side:o.side,m:o.m,power:0,
      collected:0,open_weight:0,accepted_weight:0})
    return out.orders.get(id)
  }
  function add(out,row,weight) {
    out.mass+=weight*row.mass
    out.max_balance_norm=Math.max(out.max_balance_norm,row.max_balance_norm)
    for (const name of heads) out[name]+=weight*row[name]
    row.layer_A.forEach((a,i)=>{out.layer_A[i]+=a*weight})
    for (const v of row.orders.values()) {
      const b=order(out,v)
      for (const key of ['power','collected','open_weight','accepted_weight']) b[key]+=weight*v[key]
    }
  }
  function compare(a,b) {
    const errors=heads.map(k=>Math.abs(a[k]-b[k]))
    a.layer_A.forEach((x,i)=>errors.push(Math.abs(x-b.layer_A[i])))
    let geometry=0
    for (const key of new Set([...a.orders.keys(),...b.orders.keys()])) {
      const x=a.orders.get(key), y=b.orders.get(key)
      const diff=k=>Math.abs((x?.[k]??0)-(y?.[k]??0))
      errors.push(diff('power'),diff('collected'))
      geometry=Math.max(geometry,diff('open_weight'),diff('accepted_weight'))
    }
    return {max:Math.max(...errors),geometry,collected:Math.abs(a.collected-b.collected),
      missed:Math.abs(a.missed-b.missed)}
  }
  function plain(row) {
    return {...row,orders:Array.from(row.orders.values()),mass_error:row.mass-1,
      receiver_fraction:row[side]>0?row.collected/row[side]:null}
  }
  const combined=empty()
  const by_line=lines.map(([w,powerLine])=>{
    const weight=powerLine/total, step=w/P
    check((low+1)*step>limit+Math.max(n,ns)+1e-12,'Increase lower harmonic cutoff for cone')
    const layers=profiles.map(l=>({fill:l.fill,shift_nm:l.shift_nm,thickness_nm:l.thickness_nm,
      ridge_n:indexAt(l.ridge_n,w),groove_n:indexAt(l.groove_n,w)}))
    const cache=new Map()
    // At fixed phi, |rho (cos phi,sin phi) + (m lambda/P,0)| = radius
    // is quadratic in rho. Split at every positive root on the source cap.
    function segments(phi) {
      const bounds=new Set([0,extent])
      function split(rho) {
        if (!(rho>0 && rho<limit)) return
        const x=rho/n, u=x*x/(1+Math.sqrt(1-x*x))
        if (u>extent*1e-12 && u<extent*(1-1e-12)) bounds.add(u)
      }
      const cp=Math.cos(phi), sp=Math.sin(phi)
      for (let m=-low;m<=low;m++) {
        const delta=m*step
        for (const radius of new Set([n,ns])) {
          const disc=radius**2-(delta*sp)**2
          if (disc<0) continue
          for (const sign of [-1,1]) split(-delta*cp+sign*Math.sqrt(disc))
        }
        if (!transverse) {
          const disc=na*na-(delta*sp)**2
          if (disc>=0) for (const sign of [-1,1]) split(-delta*cp+sign*Math.sqrt(disc))
        } else if (flat) {
          // The azimuth fraction of a uniform ring changes at tangencies.
          if (!m) for (const a of [Math.abs(tilt-beta),tilt+beta])
            if (a<pi/2) split(medium*Math.sin(a))
        } else {
          // Project the receiver onto this radial plane. The transverse
          // component perpendicular to the ray is fixed at -delta sin phi.
          const a=axis[0]*cp+axis[1]*sp
          const c=medium*cosine-delta*(axis[0]-a*cp)
          const radius2=medium**2-(delta*sp)**2, den=a*a+axial*axial
          const disc=den*radius2-c*c
          if (disc<=0) continue
          for (const sign of [-1,1]) {
            const x=(a*c+sign*axial*Math.sqrt(disc))/den
            if (c-a*x>=0) split(x-delta*cp)
          }
        }
      }
      const result=Array.from(bounds).sort((a,b)=>a-b)
      check(result.every((u,i)=>!i || u-result[i-1]>1e-12*extent),'Unresolved angular events')
      return result
    }
    function ray(u,phi,h) {
      const angle_deg=2*Math.asin(Math.sqrt(u/2))*180/pi
      // A homogeneous slab at fixed polar incidence is independent of
      // azimuth for the local input Stokes convention. Only m=0 couples.
      const azimuth_deg=flat?0:phi*180/pi
      if (flat) h=0
      const key=[u,azimuth_deg,h].join(',')
      if (cache.has(key)) return cache.get(key)
      work+=profiles.length*(2*h+1)**3
      check(work<=65000,'Reduce angular or harmonic grid')
      const r=solve({period_nm:P,wavelength_nm:w,incident_n:n,substrate_n:ns,
        angle_deg,azimuth_deg,layers,harmonics:h})
      const out=empty()
      out.mass=1
      out.max_balance_norm=r.balance_norm
      out.layer_A=r.layer_loss.map(L=>project(L,stokes))
      out.A=out.layer_A.reduce((s,x)=>s+x,0)
      for (const o of r.orders) {
        const b=order(out,o)
        b.open_weight=1
        b.power=power(o.jones,stokes)
        out[o.side]+=b.power
        if (o.side===side) {
          // Local Jones axes rotate with the incident ray. Compare the
          // global direction to the fixed lab axis. In the uniform case,
          // integrate the full azimuth ring analytically at each radius.
          const lateral=Math.hypot(o.direction[0],o.direction[1])
          if (!transverse) b.accepted_weight=Number(medium*lateral<=na)
          else if (flat && lateral>0) {
            const threshold=(cosine-axial*Math.abs(o.direction[2]))/(transverse*lateral)
            b.accepted_weight=Math.acos(Math.min(1,Math.max(-1,threshold)))/pi
          } else b.accepted_weight=Number(dot(axis,o.direction)>=cosine)
          b.collected=b.power*b.accepted_weight
          out.collected+=b.collected
        }
      }
      out.missed=out[side]-out.collected
      if (n*Math.sqrt(u*(2-u))>ns) {
        out.above_critical_R=out.R
        out.above_critical_T=out.T
      }
      cache.set(key,out)
      return out
    }
    // Resolve changes in the ordered radial intervals using geometry
    // alone. For each sector integrate the solid angle of every radial
    // interval before selecting representative optical rays.
    const fold=axis[1]===0 && stokes[2]===0 && stokes[3]===0
    function signature(phi,bounds) {
      const labels=[]
      for (let j=1;j<bounds.length;j++) {
        const u=(bounds[j-1]+bounds[j])/2, rho=n*Math.sqrt(u*(2-u))
        const y=rho*Math.sin(phi)
        let tags=''
        for (let m=-low;m<=low;m++) {
          const x=rho*Math.cos(phi)+m*step, r2=x*x+y*y
          const q=Math.sqrt(Math.max(0,medium**2-r2))
          const accepted=q>0 && axis[0]*x+axis[1]*y+axial*q>=medium*cosine
          tags+=Number(r2<n*n)+2*Number(r2<ns*ns)+4*Number(accepted)
        }
        labels.push(tags)
      }
      return labels.join('/')
    }
    function sectors(azimuthal) {
      if (flat) return [{phi:0,bounds:segments(0),fraction:1}]
      const span=fold?pi:2*pi
      const coarseBins=fold?M/2:M
      const count=coarseBins*Math.ceil((fold?512:1024)/coarseBins)*(azimuthal/M)
      const groups=[]
      let current
      for (let j=0;j<count;j++) {
        const phi=span*(j+0.5)/count, bounds=segments(phi)
        const key=Math.floor(j*coarseBins/count)+':'+signature(phi,bounds)
        if (current?.key!==key) {
          current={key,offset:j,rays:[]}
          groups.push(current)
        }
        current.rays.push({phi,bounds})
      }
      const bands=[]
      for (const {rays,offset} of groups) {
        const divisions=azimuthal/M
        for (let part=0;part<divisions;part++) {
          const start=Math.floor(rays.length*part/divisions)
          const end=Math.floor(rays.length*(part+1)/divisions)
          if (start===end) continue
          for (let j=1;j<rays[start].bounds.length;j++) {
            let mass=0,moment=0
            for (let k=start;k<end;k++) {
              const {phi,bounds}=rays[k]
              const width=bounds[j]-bounds[j-1]
              mass+=width
              moment+=width*phi
            }
            // Stay on an actual geometry node in this sector.
            const center=Math.floor(moment/mass*count/span)
            const {phi,bounds}=rays[Math.min(end-1,Math.max(start,center-offset))]
            const pair=[bounds[j-1],bounds[j]]
            bands.push({phi,bounds:pair,fraction:mass/(count*(pair[1]-pair[0]))})
          }
        }
      }
      return bands
    }
    const coarseGrid=sectors(M), fineGrid=sectors(2*M)
    const rows=[]
    function integrate(h,radial,azimuthal,record) {
      const result=empty()
      const grid=azimuthal===M?coarseGrid:fineGrid
      for (const {phi,bounds,fraction} of grid) {
        if (record) record.push({azimuth_deg:phi*180/pi,
          weight:fraction*(bounds.at(-1)-bounds[0])/extent,
          angles_deg:bounds.map(u=>2*Math.asin(Math.sqrt(u/2))*180/pi)})
        for (let i=1;i<bounds.length;i++) {
          const a=bounds[i-1], span=bounds[i]-a
          const nodes1=flat?nodes:radialNodes
          const weight1=flat?weights:radial===panels?embedded:radialWeights
          const panels1=flat?radial:panels
          for (let p=0;p<panels1;p++) for (let t=0;t<nodes1.length;t++) {
            if (weight1[t]===0) continue
            const v=(p+(1+nodes1[t])/2)/panels1
            const u=a+span*v*v*(3-2*v)
            const mass=weight1[t]*span*3*v*(1-v)*fraction/(panels1*extent)
            const base=ray(u,phi,h)
            add(result,base,mass)
            if (receiver_harmonics && record &&
                [...base.orders.values()].some(o=>o.accepted_weight>0)) {
              const coarse=flat?0:embedded[t]*span*3*v*(1-v)*fraction/(panels1*extent)
              rows.push({u,phi,base,mass,coarse})
            }
          }
        }
      }
      check(Math.abs(result.mass-1)<1e-10,'Angular mass error')
      return result
    }
    const segments_deg=[]
    const fine=integrate(H,2*panels,2*M,segments_deg)
    const radial=compare(fine,integrate(H,panels,2*M))
    const azimuthal=compare(fine,integrate(H,2*panels,M))
    const fourier=compare(fine,integrate(low,2*panels,2*M))
    // Independent geometry check: integrate the analytically open
    // azimuth fraction over radius, in the opposite quadrature order.
    const geometry=[]
    let geometry_error=0
    for (const [port,index] of [['R',n],['T',ns]]) for (let m=-low;m<=low;m++) {
      const open=solidAngle(n,extent,Math.abs(m)*step,index)
      if (open===0) continue
      let accepted=0, receiver_change=0
      if (port===side) {
        if (transverse) {
          accepted=receiverArea(n,extent,m*step,index,axis,beta,128)
          receiver_change=Math.abs(accepted-receiverArea(n,extent,m*step,index,axis,beta,64))
        } else accepted=solidAngle(n,extent,Math.abs(m)*step,na)
      }
      const measured=fine.orders.get(port+m)
      const gap=Math.max(Math.abs(open-(measured?.open_weight??0)),
        Math.abs(accepted-(measured?.accepted_weight??0)))
      geometry.push({side:port,m,open,accepted,gap,receiver_change})
      geometry_error=Math.max(geometry_error,gap,receiver_change)
    }
    const collection_change=Math.max(radial.collected,azimuthal.collected,fourier.collected)
    // Audit only rays with accepted propagating orders. Eligibility is
    // geometric, including accepted orders dark in the base calculation.
    // Retain the full-cone base result so R, T and missed still agree.
    let receiver_audit
    if (receiver_harmonics) {
      const before=work, start=cache.size
      const steps=[]
      let max_balance_norm=0
      if (!flat) check(work+rows.length*profiles.length*receiver_harmonics
        .reduce((s,h)=>s+(2*h+1)**3,0)<=65000,'Reduce receiver harmonic or angular grid')
      for (const h of receiver_harmonics) {
        let collected=0, signed_change=0, absolute_change=0, embedded_change=0
        const orders=new Map()
        for (const row of rows) {
          const {u,phi,base,mass,coarse}=row
          const next=ray(u,phi,h)
          max_balance_norm=Math.max(max_balance_norm,next.max_balance_norm)
          const diff=next.collected-base.collected
          collected+=mass*next.collected
          signed_change+=mass*diff
          embedded_change+=coarse*diff
          for (const [id,o] of base.orders) if (o.accepted_weight>0) {
            const value=next.orders.get(id).collected
            absolute_change+=mass*Math.abs(value-o.collected)
            orders.set(o.m,(orders.get(o.m)??0)+mass*value)
          }
          row.base=next
        }
        steps.push({harmonics:h,collected,signed_change,absolute_change,
          radial_change:flat?0:Math.abs(signed_change-embedded_change),
          orders:Array.from(orders,([m,collected])=>({side,m,collected}))})
      }
      receiver_audit={homogeneous_reduction:flat,steps,accepted_nodes:rows.length,evaluations:cache.size-start,
        work:work-before,max_balance_norm,change_from_base:steps.at(-1).collected-fine.collected}
    }
    const error=Math.max(receiver_audit?.max_balance_norm??0,
      ...((receiver_audit?.steps??[]).map(s=>Math.max(s.absolute_change,s.radial_change))),
      fine.max_balance_norm,radial.max,radial.geometry,azimuthal.max,
      azimuthal.geometry,fourier.max,geometry_error)
    evaluations+=cache.size
    add(combined,fine,weight)
    return {wavelength_nm:w,weight,...plain(fine),segments_deg,
      sectors:{coarse:coarseGrid.length,fine:fineGrid.length,mirror_y:!flat && fold},
      ...(receiver_audit?{receiver_audit}:{}),collection_change,radial,azimuthal,fourier,geometry,geometry_error,error}
  })
  const receiver_steps=receiver_harmonics?.map((h,i)=>{
    const weighted=k=>by_line.reduce((s,l)=>s+l.weight*l.receiver_audit.steps[i][k],0)
    return {harmonics:h,collected:weighted('collected'),signed_change:weighted('signed_change'),
      absolute_change:weighted('absolute_change'),radial_change:weighted('radial_change')}
  })
  return {source,device,lines,...(receiver_steps?{receiver_steps}:{}),stokes,divergence:{half_angle_deg:half,azimuths:M},
    cone:{axis,na},harmonics,atol,panels,homogeneous_reduction:flat,...plain(combined),evaluations,by_line,
    status:by_line.every(r=>r.error<=atol)?'sampled':'unresolved'}
}

// Fraction of a uniform normal source cap falling inside a transverse
// momentum disk. This never calls the optical solver or segments(phi).
function solidAngle(n,extent,delta,radius) {
  const limit=n*Math.sqrt(extent*(2-extent))
  if (radius===0 || delta>=radius+limit) return 0
  if (radius>=delta+limit) return 1
  const u=r=>(r/n)**2/(1+Math.sqrt(Math.max(0,1-(r/n)**2)))
  if (delta===0) return u(radius)/extent
  const lo=u(Math.abs(delta-radius)), hi=u(Math.min(delta+radius,limit))
  let result=delta<radius?lo:0
  for (let j=0;j<16;j++) for (let t=0;t<4;t++) {
    const v=(j+(1+nodes[t])/2)/16, x=lo+(hi-lo)*v*v*(3-2*v)
    const r=n*Math.sqrt(x*(2-x))
    const c=(r*r+delta*delta-radius*radius)/(2*r*delta)
    const fraction=Math.acos(Math.max(-1,Math.min(1,c)))/pi
    result+=fraction*(hi-lo)*3*v*(1-v)*weights[t]/16
  }
  return result/extent
}

// Independent receiver overlap. Integrate over outgoing transverse x, y.
// u=x-delta is the incident x component. At each x integrate
// dy / (n sqrt(n²-u²-y²)) analytically over the clipped y interval.
function receiverArea(n,extent,delta,index,axis,beta,panels) {
  if (!beta) return 0
  const [ax,ay,az]=axis
  const limit=n*Math.sqrt(extent*(2-extent))
  const center=Math.acos(Math.min(1,Math.max(-1,ax)))
  const lo=Math.max(delta-limit,index*Math.cos(Math.min(pi,center+beta)))
  const hi=Math.min(delta+limit,index*Math.cos(Math.max(0,center-beta)))
  if (!(hi>lo)) return 0
  const offset=Math.atan2(ay,Math.abs(az)), yz=Math.hypot(ay,az)
  const clamp=x=>Math.max(-1,Math.min(1,x))
  const splits=[lo,hi]
  if (delta!==0) {
    // Intersection of the outgoing propagation and incident pupil disks.
    const x=(index**2+delta**2-limit**2)/(2*delta)
    if (x>lo && x<hi) splits.splice(1,0,x)
  }
  let sum=0
  for (let h=1;h<splits.length;h++) for (let j=0;j<panels;j++) for (let t=0;t<4;t++) {
    const v=(j+(1+nodes[t])/2)/panels, span=splits[h]-splits[h-1]
    const x=splits[h-1]+span*v*v*(3-2*v)
    const u=x-delta, r=Math.sqrt(Math.max(0,index**2-x*x))
    if (!r) continue
    const width=Math.acos(clamp((index*Math.cos(beta)-ax*x)/(yz*r)))
    const ymax=Math.sqrt(Math.max(0,limit**2-u*u))
    const a=Math.max(-ymax,r*Math.sin(Math.max(-pi/2,offset-width)))
    const b=Math.min(ymax,r*Math.sin(Math.min(pi/2,offset+width)))
    if (!(b>a)) continue
    const scale=Math.sqrt(n*n-u*u)
    const arc=Math.asin(clamp(b/scale))-Math.asin(clamp(a/scale))
    sum+=arc*weights[t]*span*3*v*(1-v)/panels
  }
  return sum/(2*pi*extent*n)
}
