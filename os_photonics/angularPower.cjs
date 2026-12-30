'use strict'
// Power-only, diagonal p/s transfer before ideal collimation. Keep one
// unknown relative phase per polar quadrature ring, shared in azimuth.
module.exports=function angularPower(d,n,w){
  const t=d.power_table
  const valid=x=>Number.isFinite(x)&&x>=0&&x<=1
  const range=x=>valid(x)||(Array.isArray(x)&&x.length===2&&x.every(valid)&&x[0]<=x[1])
  if(!t||!Object.keys(t).every(k=>['source','kind','incident_n','wavelength_nm','interpolation','rows','analyzer','bounds_source'].includes(k))||
    d.coating!==undefined||typeof t.source!=='string'||!t.source.trim()||
    !['measured','synthetic'].includes(t.kind)||t.incident_n!==n||t.wavelength_nm!==w||
    t.interpolation!=='linear'||!Array.isArray(t.analyzer)||t.analyzer.length!==3||
    !t.analyzer.every(Number.isFinite)||Math.abs(Math.hypot(...t.analyzer)-1)>1e-12||
    !Array.isArray(t.rows)||t.rows.length<2||t.rows.length>64||
    !t.rows.every((v,i)=>Array.isArray(v)&&v.length===3&&Number.isFinite(v[0])&&
      v[0]>=0&&v[0]<=90&&(!i||v[0]>t.rows[i-1][0])&&v.slice(1).every(range)))
    throw Error('Expected sourced p,s powers, matching wavelength and host, and unit analyzer')
  const deg=180/Math.PI,rows=t.rows
  const knots=rows.flatMap(r=>r.slice(1).map(x=>valid(x)?[x,x]:x))
  const bounded=knots.some(([a,b])=>a!==b)
  if(bounded&&!(typeof t.bounds_source==='string'&&t.bounds_source.trim()))
    throw Error('Document the hard power bounds')
  const lo=Math.asin((d.inner_na??0)/n)*deg,hi=Math.asin(d.na/n)*deg
  if(rows[0][0]>lo+1e-12||rows.at(-1)[0]<hi-1e-12)
    throw Error('Incomplete angular power coverage')
  const cuts=rows.filter(([a])=>a>lo+1e-12&&a<hi-1e-12).map(([a])=>Math.cos(a/deg))
  const [Q,U,V]=t.analyzer,sign=d.side==='forward'?1:-1
  const rings=new Map()
  function add(mu,x,y,a,b,p){
    if(!rings.has(mu)){
      const theta=Math.acos(mu)*deg
      let i=1
      while(i<rows.length-1&&rows[i][0]<theta)i++
      const l=rows[i-1],h=rows[i]
      const s=Math.max(0,Math.min(1,(theta-l[0])/(h[0]-l[0])))
      rings.set(mu,{j:2*(i-1),s,A:0,B:0,P:0,S:0,re:0,im:0})
    }
    const r=rings.get(mu)
    const c=x*x-y*y,s=2*sign*x*y
    const q=Q*c+U*s,u=U*c-Q*s
    const A=p*(a[0]**2+a[1]**2),B=p*(b[0]**2+b[1]**2)
    r.P+=A
    r.S+=B
    r.A+=Math.max(0,1+q)*A/2
    r.B+=Math.max(0,1-q)*B/2
    const k=p
    const re=a[0]*b[0]+a[1]*b[1],im=a[1]*b[0]-a[0]*b[1]
    r.re+=k*(u*re+V*im)
    r.im+=k*(u*im-V*re)
  }

  function result(){
    const lower=knots.map(k=>k[0]),upper=knots.map(k=>k[1])
    const data=Array.from(rings.values(),r=>({...r,C:Math.hypot(r.re,r.im)}))
    // A*x+B*y-C*sqrt(x*y) is convex in power. Young's inequality
    // gives a global affine minorant, also at either zero boundary.
    function evaluate(z,gradient){
      let min=0,max=0,total=0
      for(const {j,s,A,B,P,S,C} of data){
        const x=(1-s)*z[j]+s*z[j+2],y=(1-s)*z[j+1]+s*z[j+3]
        const center=A*x+B*y,radius=C*Math.sqrt(x)*Math.sqrt(y)
        min+=Math.max(0,center-radius)
        max+=center+radius
        total+=P*x+S*y
        if(gradient){
          const ratio=Math.sqrt(Math.max(y,1e-20)/Math.max(x,1e-20))
          const a=A-.5*C*ratio,b=B-.5*C/ratio
          gradient[j]+=(1-s)*a
          gradient[j+1]+=(1-s)*b
          gradient[j+2]+=s*a
          gradient[j+3]+=s*b
        }
      }
      if(!Number.isFinite(min+max+total))throw Error('Unresolved angular power')
      return {min,max:Math.min(total,max),total}
    }
    const top=evaluate(upper)
    const base={rings:rings.size,relative_phase:'unknown_by_ring'}
    if(!bounded)return {...base,transmitted_W:top.total,analyzed_W:[top.min,top.max]}
    let z=knots.map(([a,b])=>(a+b)/2),best=Infinity,witness,dual=0
    for(let k=0;k<64;k++){
      const g=z.map(()=>0),{min}=evaluate(z,g)
      if(min<best){best=min;witness=z}
      const corner=g.map((v,i)=>v<0?upper[i]:lower[i])
      dual=Math.max(dual,g.reduce((sum,v,i)=>sum+v*corner[i],0))
      if(best-dual<=1e-10*top.total)break
      z=z.map((v,i)=>v+(corner[i]-v)*2/(k+2))
    }
    const bound=Math.min(best,dual)
    return {...base,transmitted_range_W:[evaluate(lower).total,top.total],
      analyzed_W:[bound,top.max],minimum_candidate_W:best,gap_W:best-bound,
      candidate_rows:rows.map(([angle],i)=>[angle,witness[2*i],witness[2*i+1]])}
  }
  return {cuts,add,result}
}
