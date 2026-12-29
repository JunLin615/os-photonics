"use strict"
const indexAt=require("./materials.cjs").indexAt
// Complex affine jet z0 + z1 u with disk remainder, -1 <= u <= 1.
const add=([a,b],[x,y])=>[a+x,b+y]
const mul=([a,b],[x,y])=>[a*x-b*y,a*y+b*x]
const times=([a,b],s)=>[a*s,b*s]
const abs=z=>Math.hypot(...z)
const div=([a,b],[x,y])=>[(a*x+b*y)/(x*x+y*y),(b*x-a*y)/(x*x+y*y)]
const real=x=>[[x,0],[0,0],0]
const plus=([a,b,e],[x,y,f])=>[add(a,x),add(b,y),e+f]
const scale=([a,b,e],s)=>[times(a,s),times(b,s),Math.abs(s)*e]
const product=([a,b,e],[x,y,f])=>[mul(a,x),add(mul(a,y),mul(b,x)),
  abs(a)*f+abs(x)*e+(abs(b)+e)*(abs(y)+f)]
const wide=Symbol("wide")
function ratio([a,b,e],[x,y,f]){
  const m=abs(x)-abs(y)-f
  if(!(m>1e-12))throw wide
  const z=div(a,x),v=div(add(b,times(mul(z,y),-1)),x)
  return [z,v,(e+abs(z)*f+abs(v)*(abs(y)+f))/m]
}
function root([[a,b],d,e]){
  const h=Math.hypot(a,b),r=abs(d)+e
  if(!(h>r+1e-12))throw wide
  const u=Math.sqrt((h+Math.abs(a))/2)
  const q=a>=0?[u,b/(2*u)]:[b/(2*u),u]
  return [q,div(d,times(q,2)),e/(2*Math.sqrt(h))+r*r/(8*(h-r)**1.5)]
}
function wave([[x,y],d,e]){
  if(!(Math.abs(x)<1e7))throw wide
  const c=times([Math.cos(x),Math.sin(x)],Math.exp(-y))
  return [c,mul(c,[-d[1],d[0]]),e+.5*(abs(d)+e)**2+1e-13*(1+Math.abs(x))]
}

module.exports=function configure(media,thickness,angle,pol){
  if(![media[0],media.at(-1)].every(m=>typeof m==="number"||Array.isArray(m)&&m[1]===0)||
      media.some(m=>m?.model))throw Error("Taylor bounds need linear tables and constant real half spaces")
  const sx=indexAt(media[0],1)[0]*Math.sin(angle*Math.PI/180)
  if(Math.abs(sx)>=indexAt(media.at(-1),1)[0])throw Error("Require propagating output")
  return (a,b)=>{
    try{
      const lambda=[[(a+b)/2,0],[(b-a)/2,0],0]
      const layers=media.map(m=>{
        const x=indexAt(m,a),y=indexAt(m,b)
        const n=[times(add(x,y),.5),times(add(y,times(x,-1)),.5),0]
        const eps=product(n,n),q=root(plus(eps,real(-sx*sx)))
        return {q,Y:pol==="s"?q:ratio(eps,q)}
      })
      let r=real(0),t=real(1)
      for(let i=thickness.length;i>=0;i--){
        const x=layers[i].Y,y=layers[i+1].Y
        const f=ratio(plus(x,scale(y,-1)),plus(x,y))
        const p=i===thickness.length?real(1):wave(scale(ratio(layers[i+1].q,lambda),2*Math.PI*thickness[i]))
        const back=product(r,product(p,p)),den=plus(real(1),product(f,back))
        r=ratio(plus(f,back),den)
        t=ratio(product(plus(real(1),f),product(p,t)),den)
      }
      const [z,d,e]=t,g=layers.at(-1).Y[0][0]/layers[0].Y[0][0]
      const center=g*abs(z)**2,slope=2*g*(z[0]*d[0]+z[1]*d[1])
      const radius=g*(2*abs(z)*e+(abs(d)+e)**2)+1e-10*layers.length
      if([center,slope,radius].every(Number.isFinite)&&radius<1)return {center,slope,radius}
    }catch(err){if(err!==wide)throw err}
    return {center:.5,slope:0,radius:.5}
  }
}
