'use strict'

// Parseval powers of a coherent uniform disk of incident power waves.
// A compact pupil with disjoint translates allows a diagonal integral.
function check(ok,msg) { if (!ok) throw new RangeError(msg) }
const pi=Math.PI
const abs2=([x,y])=>x*x+y*y
const add=([a,b],[c,d])=>[a+c,b+d]
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c]
const mix=([a,b],[c,d],x,y)=>[a*x+c*y,b*x+d*y]

module.exports=function crossedbeam(spec,base,central,run) {
  const {source,power_W:watts,na:r,pupil_na:p=r,jones=[1,0],azimuths:M=4}=spec??{}
  const {incident_n:ni=1,substrate_n:ns=1,period_nm:px,period_y_nm:py=px,wavelength_nm:w}=base
  const H=central.harmonics,L=central.layer_loss.length
  check(typeof source==='string' && source.trim() && Number.isFinite(watts) && watts>0 &&
    Number.isFinite(r) && r>0 && r<Math.min(ni,ns) && Number.isFinite(p) && p>=0 && p<=r,
    'Require source, positive power_W and 0 <= pupil_na <= na below both indices')
  check(Array.isArray(jones) && jones.length===2,'Use x,y Jones pair')
  const J=jones.map(z=>Number.isFinite(z)?[z,0]:z)
  check(J.every(z=>Array.isArray(z) && z.length===2 && z.every(Number.isFinite)) &&
    Math.abs(abs2(J[0])+abs2(J[1])-1)<1e-12,'Require unit x,y Jones vector')
  check(spec && Object.keys(spec).every(k=>['source','power_W','na','pupil_na','jones','azimuths'].includes(k)),
    'Use the normal disk pupil fields only')
  const g=Math.min(w/px,w/py)
  check(2*r<g,'Incident angular spectra overlap between diffraction orders')
  check((H+1)*g>Math.max(ni,ns)+r+1e-12,'Increase harmonic coverage of pupil')
  for (let m=-H;m<=H;m++) for (let n=-H;n<=H;n++) {
    const center=Math.hypot(m*w/px,n*w/py)
    check([ni,ns].every(a=>Math.abs(center-a)>r+1e-12),'Pupil crosses a Rayleigh cutoff')
  }
  const area=(p/r)**2, bounds=area>0 && area<1?[0,area,1]:[0,1]
  check(Number.isInteger(M) && M>=4 && M<=32 && M%4===0 &&
    (bounds.length-1)*8*M*L*(2*H+1)**6<=1000000,'Reduce beam angular, layer or harmonic budget')
  check((p===0 || area>0) && (p===r || area<1),'Unresolved pupil area')
  const cache=new Map()
  const labels=central.orders.map(o=>({m:o.m,n:o.n,side:o.side}))
  const blank=()=>({R:0,T:0,A:0,T00:0,cross_T00:0,collected_T00:0,collected_cross_T00:0,
    layers:Array(L).fill(0),orders:labels.map(()=>0)})
  function deposit(out,v,phi,f,accepted) {
    const c=Math.cos(phi),s=Math.sin(phi)
    // Rotate the laboratory drive onto local p,s by the minimal rotation
    // z -> k. Undo that rotation on the transmitted specular wave.
    const u=mix(...J,c,s), t=mix(...J,-s,c)
    v.orders.forEach(({m,n,side,jones},i)=>{
      check(labels[i]?.m===m && labels[i].n===n && labels[i].side===side,'Order mismatch')
      const [a,b]=jones.map(([x,y])=>add(mul(x,u),mul(y,t)))
      const power=f*(abs2(a)+abs2(b))
      out[side]+=power
      out.orders[i]+=power
      if (m===0 && n===0 && side==='T') {
        const X=mix(a,b,c,-s),Y=mix(a,b,s,c)
        const cross=f*abs2(mix(mul(J[0],Y),mul(J[1],X),1,-1))
        out.T00+=power
        out.cross_T00+=cross
        out.collected_T00+=power*accepted
        out.collected_cross_T00+=cross*accepted
      }
    })
    const pair=[u,t]
    v.layer_loss.forEach((matrix,j)=>{
      const value=matrix.reduce((total,[x,y],k)=>{
        const [a,b]=add(mul(x,u),mul(y,t))
        return total+a*pair[k][0]+b*pair[k][1]
      },0)
      out.layers[j]+=f*value
      out.A+=f*value
    })
  }
  function integrate(count,two) {
    const out=blank()
    for (let j=1;j<bounds.length;j++) {
      const a=bounds[j-1],delta=bounds[j]-a
      for (const node of two?[-1/Math.sqrt(3),1/Math.sqrt(3)]:[0]) {
        const fraction=a+delta*(1+node)/2
        const angle_deg=Math.asin(r*Math.sqrt(fraction)/ni)*180/pi
        for (let i=0;i<count;i++) {
          const azimuth_deg=360*i/count, key=[fraction,azimuth_deg].join(',')
          if (!cache.has(key)) cache.set(key,run({...base,angle_deg,azimuth_deg}))
          deposit(out,cache.get(key),azimuth_deg*pi/180,delta/count/(two?2:1),j===1 && p>0?1:0)
        }
      }
    }
    return out
  }
  const fine=integrate(2*M,true)
  const plane=blank()
  deposit(plane,central,0,1,area)
  const keys=['R','T','A','T00','cross_T00','collected_T00','collected_cross_T00']
  function changes(other) {
    const diff=Object.fromEntries(keys.map(k=>[k,fine[k]-other[k]]))
    const layers=fine.layers.map((x,j)=>x-other.layers[j])
    const orders=fine.orders.map((x,j)=>x-other.orders[j])
    return {...diff,layers,orders,max:Math.max(...[...Object.values(diff),...layers,...orders].map(Math.abs))}
  }
  const radial=changes(integrate(2*M,false)),azimuthal=changes(integrate(M,true))
  const powers_W=Object.fromEntries(keys.map(k=>[k,watts*fine[k]]))
  check(Object.values(powers_W).every(Number.isFinite),'Unresolved beam power')
  return {source,power_W:watts,na:r,pupil_na:p,jones:J,azimuths:M,area_fraction:area,
    ...fine,order_labels:labels,powers_W,layer_W:fine.layers.map(v=>v*watts),
    balance_W:watts*(1-fine.R-fine.T-fine.A),evaluations:cache.size,
    frozen:plane,angular_correction:changes(plane),radial,azimuthal,
    warnings:['harmonic_refinement_required','infinite_array','no_spatial_heat_map']}
}
