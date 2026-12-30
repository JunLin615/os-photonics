'use strict'
const pi=Math.PI
const norm=([a,b])=>a*a+b*b
const mul=([a,b],[x,y])=>[a*x-b*y,a*y+b*x]

// Independently integrate outgoing angular density in glass. Split at
// specular pupil discontinuities, user bin edges and both light lines.
module.exports=function detector(edges,pupil,focus,energy,power,k,m,tm,radiation,n,integrate) {
  const critical=Math.asin(1/m)
  const bins=pupil.map(p=>({a:p.amplitude,l:p.range_deg[0]*pi/180,h:p.range_deg[1]*pi/180}))
  const cuts=[-critical,critical,...bins.flatMap(p=>[p.l,p.h])]
  return edges.slice(1).map((right,i)=>{
    const left=edges[i],l=left*pi/180,h=right*pi/180
    const corners=[l,...cuts.filter(v=>v>l&&v<h),h].sort((a,b)=>a-b)
    let direct=0,scattered=0,cross=0,total=0
    for(let j=1;j<corners.length;j++) {
      const a=corners[j-1],span=corners[j]-a
      if(!span)continue
      const input=bins.find(p=>p.l<=a&&a<p.h)
      integrate(1,Math.max(1,Math.ceil(n*span*2/pi)),(t,weight)=>{
        const theta=a+span*Math.sin(pi*t/2)**2
        const W=weight*span*pi*Math.sin(pi*t)/2
        const q=m*Math.sin(theta),v=m*Math.cos(theta)
        const w=Math.abs(q)<1?[Math.sqrt(1-q*q),0]:[0,Math.sqrt(q*q-1)]
        const [x,y]=radiation(q,w,[v,0],[0,0],false).lower
        const f=Math.sqrt(m)/(4*pi)
        const signal=[-y*f,x*f]
        let ref=[0,0]
        if(input) {
          const Y=tm?m*m:1
          const d=(v+Y*w[0])**2+(Y*w[1])**2
          const r=[(v*v-Y*Y*norm(w))/d,-2*v*Y*w[1]/d]
          const phase=k*(v*focus[1]-q*focus[0])
          const scale=1/Math.sqrt(energy)
          ref=mul(mul(input.a,r),[scale*Math.cos(phase),scale*Math.sin(phase)])
        }
        direct+=W*norm(ref)
        scattered+=W*norm(signal)
        cross+=2*W*(ref[0]*signal[0]+ref[1]*signal[1])
        total+=W*norm([ref[0]+signal[0],ref[1]+signal[1]])
      })
    }
    return {range_deg:[left,right],background_W:direct*power,scattered_W:scattered*power,
      interference_W:cross*power,total_W:total*power}
  })
}
