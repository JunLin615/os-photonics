"use strict"
const indexAt=require("./materials.cjs").indexAt
// Complex affine jet z0 + z1 u + z2 v + z3 w with disk remainder, -1 <= u,v,w <= 1.
const add=([a,b],[x,y])=>[a+x,b+y]
const mul=([a,b],[x,y])=>[a*x-b*y,a*y+b*x]
const times=([a,b],s)=>[a*s,b*s]
const abs=z=>Math.hypot(...z)
const div=([a,b],[x,y])=>[(a*x+b*y)/(x*x+y*y),(b*x-a*y)/(x*x+y*y)]
const zero=[0,0]
const real=x=>[[x,0],zero,zero,zero,0]
const plus=([a,b,c,d,e],[x,y,w,v,f])=>[add(a,x),add(b,y),add(c,w),add(d,v),e+f]
const scale=([a,b,c,d,e],s)=>[times(a,s),times(b,s),times(c,s),times(d,s),Math.abs(s)*e]
const product=([a,b,c,d,e],[x,y,w,v,f])=>[mul(a,x),add(mul(a,y),mul(b,x)),
  add(mul(a,w),mul(c,x)),add(mul(a,v),mul(d,x)),
  abs(a)*f+abs(x)*e+(abs(b)+abs(c)+abs(d)+e)*(abs(y)+abs(w)+abs(v)+f)]
const conj=z=>[z[0],-z[1]]
const conjugate=([a,b,c,d,e])=>[conj(a),conj(b),conj(c),conj(d),e]
const wide=Symbol("wide")
function ratio([a,b,c,d,e],[x,y,w,v,f]){
  const r=abs(y)+abs(w)+abs(v)+f,m=abs(x)-r
  if(!(m>1e-12))throw wide
  const z=div(a,x),linear=(p,q)=>div(add(p,times(mul(z,q),-1)),x)
  const l=linear(b,y),h=linear(c,w),k=linear(d,v)
  return [z,l,h,k,(e+abs(z)*f+(abs(l)+abs(h)+abs(k))*r)/m]
}
function root([[a,b],d,s,j,e]){
  const h=Math.hypot(a,b),r=abs(d)+abs(s)+abs(j)+e
  if(!(h>r+1e-12))throw wide
  const u=Math.sqrt((h+Math.abs(a))/2)
  const q=a>=0?[u,b/(2*u)]:[b/(2*u),u],t=times(q,2)
  return [q,div(d,t),div(s,t),div(j,t),e/(2*Math.sqrt(h))+r*r/(8*(h-r)**1.5)]
}
function wave([[x,y],d,s,j,e]){
  if(!(Math.abs(x)<1e7))throw wide
  const c=times([Math.cos(x),Math.sin(x)],Math.exp(-y))
  const derivative=v=>mul(c,[-v[1],v[0]])
  return [c,derivative(d),derivative(s),derivative(j),e+.5*(abs(d)+abs(s)+abs(j)+e)**2+1e-13*(1+Math.abs(x))]
}

module.exports=function configure(media,thickness,angle,pol,[lo,hi]=[1,1],radii=[],quantity='T',window,angles=[angle,angle],errors=[],pointRadii,loss,phasor){
  const indexDisk=[0,...errors.map(pair=>Math.hypot(...pair)),0]
  const path=thickness.map((d,i)=>[[Math.PI*d*(lo+hi),0],zero,
    [Math.PI*d*(hi-lo),0],zero,2*Math.PI*(radii[i]??0)])
  if(pointRadii){
    // At one wavelength and angle the first and third coordinates
    // are free for the two widest reference thickness intervals.
    const order=thickness.map((_,i)=>i).sort((i,j)=>pointRadii[j]-pointRadii[i])
    const multiplier=[[Math.PI*(lo+hi),0],zero,[Math.PI*(hi-lo),0],zero,0]
    thickness.forEach((d,i)=>{
      const h=pointRadii[i]
      path[i]=product(multiplier,[[d,0],[order[0]===i?h:0,0],zero,
        [!loss&&order[1]===i?h:0,0],order[0]===i||(!loss&&order[1]===i)?0:h])
    })
  }
  if(![media[0],media.at(-1)].every(m=>typeof m==="number"||Array.isArray(m)&&m[1]===0)||
      media.some(m=>m?.model))throw Error("Taylor bounds need linear tables and constant real half spaces")
  const squares=angles.map(v=>(indexAt(media[0],1)[0]*Math.sin(v*Math.PI/180))**2)
  const high=Math.max(...squares),low=angles[0]*angles[1]<=0?0:Math.min(...squares)
  if(high>=indexAt(media.at(-1),1)[0]**2)throw Error("Require propagating output")
  const transverse=[[-(high+low)/2,0],zero,zero,[-(high-low)/2,0],0]
  return (a,b)=>{
    if(pointRadii&&(a!==b||angles[0]!==angles[1]))throw Error("Point thickness basis requires one ray")
    try{
      const lambda=[[(a+b)/2,0],[(b-a)/2,0],zero,zero,0]
      const layers=media.map((m,i)=>{
        const x=indexAt(m,a),y=indexAt(m,b)
        const n=[times(add(x,y),.5),times(add(y,times(x,-1)),.5),zero,zero,indexDisk[i]??0]
        if(loss&&i===loss.index)n[3]=[0,loss.radius]
        const eps=product(n,n),q=root(plus(eps,transverse))
        return {q,Y:pol==="s"?q:ratio(eps,q)}
      })
      let r=real(0),t=real(1)
      const interfaces=[]
      for(let i=thickness.length;i>=0;i--){
        const x=layers[i].Y,y=layers[i+1].Y
        const f=ratio(plus(x,scale(y,-1)),plus(x,y))
        const p=i===thickness.length?real(1):wave(product(ratio(layers[i+1].q,lambda),path[i]))
        const back=product(r,product(p,p)),den=plus(real(1),product(f,back))
        r=ratio(plus(f,back),den)
        if(window)interfaces[i]={r,advance:ratio(product(plus(real(1),f),p),den)}
        t=ratio(product(plus(real(1),f),product(p,t)),den)
      }
      function measured([a,b,c,d,e]){
        const radius=e+1e-10*layers.length
        if(![a[0],b[0],c[0],d[0],radius].every(Number.isFinite)||radius>=1)throw wide
        return {center:a[0],slope:b[0],drift:c[0],angular:d[0],radius}
      }
      if(window){
        // At cut i take the total tangential fields just before interface i.
        // In an absorbing medium the real flux includes interference.
        const [left,right]=window
        let forward=real(1),entrance
        for(let i=0;i<=right;i++){
          if(i===left||i===right){
            const backward=product(forward,interfaces[i].r)
            const E=plus(forward,backward)
            const H=product(layers[i].Y,plus(forward,scale(backward,-1)))
            const power=product(E,conjugate(H))
            if(i===left)entrance=power
            else {
              return measured(ratio(plus(entrance,scale(power,-1)),layers[0].Y))
            }
          }
          forward=product(forward,interfaces[i].advance)
        }
      }
      if(quantity==="fringe"){
        // Phase origin at the incident-side substrate interface.
        // Replace the incident material occupied by the entire coating.
        const retreat=scale(product(ratio(layers[0].q,lambda),path.reduce(plus,real(0))),-2)
        const signal=product(r,wave(retreat))
        const cross=product(signal,conjugate([phasor.mean,zero,zero,zero,phasor.error]))
        const dc=plus(real(1),product(r,conjugate(r)))
        return measured(scale(plus(dc,scale(cross,2)),.25))
      }
      const R=product(r,conjugate(r))
      if(quantity==="R")return measured(R)
      const T=product(product(t,conjugate(t)),ratio(layers.at(-1).Y,layers[0].Y))
      return measured(quantity==="T"?T:plus(real(1),scale(plus(R,T),-1)))
    }catch(err){if(err!==wide)throw err}
    return {center:.5,slope:0,drift:0,angular:0,radius:.5}
  }
}
