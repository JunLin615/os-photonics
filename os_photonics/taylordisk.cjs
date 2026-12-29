"use strict"
const indexAt=require("./materials.cjs").indexAt
// Complex affine jet z0 + z1 u + z2 v with disk remainder, -1 <= u,v <= 1.
const add=([a,b],[x,y])=>[a+x,b+y]
const mul=([a,b],[x,y])=>[a*x-b*y,a*y+b*x]
const times=([a,b],s)=>[a*s,b*s]
const abs=z=>Math.hypot(...z)
const div=([a,b],[x,y])=>[(a*x+b*y)/(x*x+y*y),(b*x-a*y)/(x*x+y*y)]
const zero=[0,0]
const real=x=>[[x,0],zero,zero,0]
const plus=([a,b,c,e],[x,y,w,f])=>[add(a,x),add(b,y),add(c,w),e+f]
const scale=([a,b,c,e],s)=>[times(a,s),times(b,s),times(c,s),Math.abs(s)*e]
const product=([a,b,c,e],[x,y,w,f])=>[mul(a,x),add(mul(a,y),mul(b,x)),add(mul(a,w),mul(c,x)),
  abs(a)*f+abs(x)*e+(abs(b)+abs(c)+e)*(abs(y)+abs(w)+f)]
const conjugate=([a,b,c,e])=>[[a[0],-a[1]],[b[0],-b[1]],[c[0],-c[1]],e]
const wide=Symbol("wide")
function ratio([a,b,c,e],[x,y,w,f]){
  const r=abs(y)+abs(w)+f,m=abs(x)-r
  if(!(m>1e-12))throw wide
  const z=div(a,x),linear=(p,q)=>div(add(p,times(mul(z,q),-1)),x)
  const v=linear(b,y),h=linear(c,w)
  return [z,v,h,(e+abs(z)*f+(abs(v)+abs(h))*r)/m]
}
function root([[a,b],d,s,e]){
  const h=Math.hypot(a,b),r=abs(d)+abs(s)+e
  if(!(h>r+1e-12))throw wide
  const u=Math.sqrt((h+Math.abs(a))/2)
  const q=a>=0?[u,b/(2*u)]:[b/(2*u),u]
  return [q,div(d,times(q,2)),div(s,times(q,2)),e/(2*Math.sqrt(h))+r*r/(8*(h-r)**1.5)]
}
function wave([[x,y],d,s,e]){
  if(!(Math.abs(x)<1e7))throw wide
  const c=times([Math.cos(x),Math.sin(x)],Math.exp(-y))
  const derivative=v=>mul(c,[-v[1],v[0]])
  return [c,derivative(d),derivative(s),e+.5*(abs(d)+abs(s)+e)**2+1e-13*(1+Math.abs(x))]
}

module.exports=function configure(media,thickness,angle,pol,[lo,hi]=[1,1],radii=[],quantity='T',window){
  const path=thickness.map((d,i)=>[[Math.PI*d*(lo+hi),0],zero,
    [Math.PI*d*(hi-lo),0],2*Math.PI*(radii[i]??0)])
  if(![media[0],media.at(-1)].every(m=>typeof m==="number"||Array.isArray(m)&&m[1]===0)||
      media.some(m=>m?.model))throw Error("Taylor bounds need linear tables and constant real half spaces")
  const sx=indexAt(media[0],1)[0]*Math.sin(angle*Math.PI/180)
  if(Math.abs(sx)>=indexAt(media.at(-1),1)[0])throw Error("Require propagating output")
  return (a,b)=>{
    try{
      const lambda=[[(a+b)/2,0],[(b-a)/2,0],zero,0]
      const layers=media.map(m=>{
        const x=indexAt(m,a),y=indexAt(m,b)
        const n=[times(add(x,y),.5),times(add(y,times(x,-1)),.5),zero,0]
        const eps=product(n,n),q=root(plus(eps,real(-sx*sx)))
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
      function flux([z,d,s,e],g){
        const center=g*abs(z)**2,slope=2*g*(z[0]*d[0]+z[1]*d[1])
        const drift=2*g*(z[0]*s[0]+z[1]*s[1])
        const radius=g*(2*abs(z)*e+(abs(d)+abs(s)+e)**2)+1e-10*layers.length
        return {center,slope,drift,radius}
      }
      const T=flux(t,layers.at(-1).Y[0][0]/layers[0].Y[0][0])
      const R=flux(r,1)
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
              const [a,b,c,e]=scale(plus(entrance,scale(power,-1)),1/layers[0].Y[0][0])
              const radius=e+1e-10*layers.length
              if(![a[0],b[0],c[0],radius].every(Number.isFinite)||radius>=1)throw wide
              return {center:a[0],slope:b[0],drift:c[0],radius}
            }
          }
          forward=product(forward,interfaces[i].advance)
        }
      }
      // Combine both linear terms before taking absolute values.
      const {center,slope,drift,radius}=quantity==='T'?T:quantity==='R'?R:{
        center:1-T.center-R.center,slope:-T.slope-R.slope,
        drift:-T.drift-R.drift,radius:T.radius+R.radius}
      if([center,slope,drift,radius].every(Number.isFinite)&&radius<1)return {center,slope,drift,radius}
    }catch(err){if(err!==wide)throw err}
    return {center:.5,slope:0,drift:0,radius:.5}
  }
}
