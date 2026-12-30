'use strict'
// Power-only, diagonal p/s transfer before ideal collimation. Keep one
// unknown relative phase per polar quadrature ring, shared in azimuth.
module.exports=function angularPower(d,n,w){
  const t=d.power_table
  if(!t||!Object.keys(t).every(k=>['source','kind','incident_n','wavelength_nm','interpolation','rows','analyzer'].includes(k))||
    d.coating!==undefined||typeof t.source!=='string'||!t.source.trim()||
    !['measured','synthetic'].includes(t.kind)||t.incident_n!==n||t.wavelength_nm!==w||
    t.interpolation!=='linear'||!Array.isArray(t.analyzer)||t.analyzer.length!==3||
    !t.analyzer.every(Number.isFinite)||Math.abs(Math.hypot(...t.analyzer)-1)>1e-12||
    !Array.isArray(t.rows)||t.rows.length<2||t.rows.length>64||
    !t.rows.every((v,i)=>Array.isArray(v)&&v.length===3&&v.every(Number.isFinite)&&
      v[0]>=0&&v[0]<=90&&(!i||v[0]>t.rows[i-1][0])&&v.slice(1).every(x=>x>=0&&x<=1)))
    throw Error('Expected sourced p,s powers, matching wavelength and host, and unit analyzer')
  const deg=180/Math.PI,rows=t.rows
  const lo=Math.asin((d.inner_na??0)/n)*deg,hi=Math.asin(d.na/n)*deg
  if(rows[0][0]>lo+1e-12||rows.at(-1)[0]<hi-1e-12)
    throw Error('Incomplete angular power coverage')
  const cuts=rows.filter(([a])=>a>lo+1e-12&&a<hi-1e-12).map(([a])=>Math.cos(a/deg))
  const [Q,U,V]=t.analyzer,sign=d.side==='forward'?1:-1
  const rings=new Map()
  let center=0,total=0
  function add(mu,x,y,a,b,p){
    if(!rings.has(mu)){
      const theta=Math.acos(mu)*deg
      let i=1
      while(i<rows.length-1&&rows[i][0]<theta)i++
      const l=rows[i-1],h=rows[i]
      const s=Math.max(0,Math.min(1,(theta-l[0])/(h[0]-l[0])))
      const power=j=>(1-s)*l[j]+s*h[j]
      rings.set(mu,{tp:power(1),ts:power(2),re:0,im:0})
    }
    const r=rings.get(mu)
    const c=x*x-y*y,s=2*sign*x*y
    const q=Q*c+U*s,u=U*c-Q*s
    const A=p*r.tp*(a[0]**2+a[1]**2),B=p*r.ts*(b[0]**2+b[1]**2)
    total+=A+B
    center+=((1+q)*A+(1-q)*B)/2
    const k=p*Math.sqrt(r.tp*r.ts)
    const re=a[0]*b[0]+a[1]*b[1],im=a[1]*b[0]-a[0]*b[1]
    r.re+=k*(u*re+V*im)
    r.im+=k*(u*im-V*re)
  }
  function result(){
    const radius=Array.from(rings.values()).reduce((s,r)=>s+Math.hypot(r.re,r.im),0)
    if(!Number.isFinite(total+radius+center))throw Error('Unresolved angular power')
    const clip=x=>Math.max(0,Math.min(total,x))
    return {transmitted_W:total,analyzed_W:[clip(center-radius),clip(center+radius)],
      rings:rings.size,relative_phase:'unknown_by_ring'}
  }
  return {cuts,add,result}
}
