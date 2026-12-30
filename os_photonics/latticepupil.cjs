'use strict'
const mode=require('./openplate.cjs')
const pi=Math.PI
const pair=v=>Array.isArray(v)&&v.length===2&&v.every(Number.isFinite)
const check=v=>{if(!v)throw Error('Invalid or unresolved incident glass pupil')}

module.exports=function pupil({source,pupil,focus_nm=[0,0],panels=3,power_W},m,step,h,tm,height,gap,size,coordinate) {
  check(typeof source==='string'&&source.trim()&&Number.isFinite(power_W)&&power_W>0&&
    pair(focus_nm)&&Array.isArray(pupil)&&pupil.length&&pupil.length<=32&&
    Number.isInteger(panels)&&panels>=1&&panels<=32&&step*m<2)
  const critical=coordinate==='gradient'?Math.asin(1/m):Math.asin(Math.min(1,2*Math.asin(step/2)/(step*m)))
  let energy=0,last=-90
  for(const {range_deg:r,amplitude:a} of pupil) {
    check(pair(r)&&pair(a)&&r[0]>=last&&r[1]>r[0]&&r[1]<=90)
    energy+=Math.hypot(...a)**2*(r[1]-r[0])*pi/180
    last=r[1]
  }
  check(energy>0&&Number.isFinite(energy))
  const rays=[]
  let incident=0,reflected=0,mismatch=0
  for(const {range_deg:r,amplitude:[re,im]} of pupil) {
    const [l,b]=r.map(t=>t*pi/180)
    // Measure exactly the incident fraction assigned to different sides
    // of the continuum light line by the chosen discrete coordinate.
    const edge=Math.asin(1/m)
    const wrong=(x,y)=>Math.max(0,Math.min(b,y)-Math.max(l,x))
    mismatch+=(re*re+im*im)*(wrong(edge,critical)+wrong(-critical,-edge))/energy
    const knots=[l,...[-critical,critical].filter(t=>l<t&&t<b),b]
    for(let j=1;j<knots.length;j++) {
      const a=knots[j-1],width=knots[j]-a
      for(let n=0;n<panels;n++) for(const [node,weight] of [
        [.1834346424956498,.362683783378362],[.525532409916329,.3137066458778873],
        [.7966664774136267,.2223810344533745],[.9602898564975363,.1012285362903763]
      ]) for(const sign of [-1,1]) {
        const u=(n+(1+sign*node)/2)/panels,t=a+width*Math.sin(pi*u/2)**2
        const W=weight*width*pi*Math.sin(pi*u)/(4*panels)
        const ray=mode(m,step,t*180/pi,tm,height,gap,true,coordinate)
        const {kx,substrate_kz:kz,r}=ray.background
        // Parseval in transverse lattice phase. Bond flux is proportional
        // to sin(kz). Different transverse coordinates change d kx / d theta.
        const jac=step*m*Math.cos(t)/(coordinate==='gradient'?Math.cos(kx/2):1)
        const scale=W*Math.sqrt(jac/(energy*Math.sin(kz)))
        const phase=(kz*focus_nm[1]-kx*focus_nm[0])/h
        check(Number.isFinite(scale+phase)&&Math.abs(phase)<1e7)
        const x=Math.cos(phase)*scale,y=Math.sin(phase)*scale
        const a0=x*re-y*im,b0=y*re+x*im
        rays.push({field:ray.incident,a:a0,b:b0,q:2*Math.sin(kx/2)/step,
          d:[a0,b0],r,t:ray.background.t})
        const fraction=W*(re*re+im*im)/energy
        incident+=fraction
        reflected+=fraction*(r[0]**2+r[1]**2)
      }
    }
  }
  check(rays.length*size<=2e6&&Math.abs(incident-1)<1e-10)
  function field(c) {
    let re=0,im=0
    for(const ray of rays) {
      const [a,b]=ray.field(c)
      re+=ray.a*a-ray.b*b
      im+=ray.a*b+ray.b*a
    }
    return [re,im]
  }
  return {field,rays,background:{source,coordinate,power_W,panels,nodes:rays.length,
    light_line_mismatch:mismatch,critical_deg:critical*180/pi,bare_reflected:Math.min(1,reflected),normalization:incident}}
}
