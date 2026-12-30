'use strict'
const mode=require('./openplate.cjs')
const pi=Math.PI
const pair=v=>Array.isArray(v)&&v.length===2&&v.every(Number.isFinite)
const check=v=>{if(!v)throw Error('Invalid or unresolved incident glass pupil')}

module.exports=function pupil({source,pupil,focus_nm=[0,0],panels=3,power_W,glass_edges_deg:g,receiver_coordinate:receiver},m,step,h,tm,height,gap,size,coordinate) {
  check(typeof source==='string'&&source.trim()&&Number.isFinite(power_W)&&power_W>0&&
    pair(focus_nm)&&Array.isArray(pupil)&&pupil.length&&pupil.length<=32&&
    Number.isInteger(panels)&&panels>=1&&panels<=32&&step*m<2)
  const critical=coordinate==='gradient'?Math.asin(1/m):Math.asin(Math.min(1,2*Math.asin(step/2)/(step*m)))
  if(receiver!==undefined)check(g!==undefined&&(receiver==='gradient'||receiver==='flux'))
  if(g!==undefined) check((coordinate==='gradient'||receiver!==undefined)&&Array.isArray(g)&&g.length<=33&&
    g[0]===-90&&g[g.length-1]===90&&g.every((x,i)=>Number.isFinite(x)&&(!i||x-g[i-1]>1e-7)))
  const rho=step*m/2
  const gradient=g?.map(t=>receiver==='flux'?invert(t,rho):t*pi/180)
  // A phase-matched source can underfill the lattice's propagating disk.
  const edges=gradient?.map(t=>coordinate==='gradient'?t:
    Math.asin(Math.max(-1,Math.min(1,Math.asin(rho*Math.sin(t))/rho))))
  const bins=g?.slice(1).map((x,i)=>({range_deg:[g[i],x],coordinate:receiver??'gradient',
    gradient_rad:gradient.slice(i,i+2),direct:0,cross:0}))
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
    const knots=[l,...new Set([-critical,critical,...(edges||[])].sort((a,b)=>a-b).filter(t=>l<t&&t<b)),b]
    for(let j=1;j<knots.length;j++) {
      const a=knots[j-1],width=knots[j]-a
      quadrature(a,width,panels,(t,W)=>{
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
        const direct=fraction*(r[0]**2+r[1]**2)
        reflected+=direct
        if(edges) {
          const bin=edges.findIndex(v=>v>a)-1
          check(bin>=0)
          rays[rays.length-1].bin=bin
          bins[bin].direct+=direct
        }
      })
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
  return {field,rays,bins,background:{source,coordinate,power_W,panels,nodes:rays.length,
    light_line_mismatch:mismatch,critical_deg:critical*180/pi,bare_reflected:Math.min(1,reflected),normalization:incident}}
}


function quadrature(a,width,panels,visit) {
  for(let n=0;n<panels;n++) for(const [node,weight] of [
    [.1834346424956498,.362683783378362],[.525532409916329,.3137066458778873],
    [.7966664774136267,.2223810344533745],[.9602898564975363,.1012285362903763]
  ]) for(const sign of [-1,1]) {
    const u=(n+(1+sign*node)/2)/panels,t=a+width*Math.sin(pi*u/2)**2
    const W=weight*width*pi*Math.sin(pi*u)/(4*panels)
    visit(t,W)
  }
}
module.exports.quadrature=quadrature

// Invert the bond-flux direction atan2(sin xi, sin zeta).
// For u=sin²(t), the sign of its derivative is the sign of
// (1-rho²)(1-2 rho² u(1-u)), positive inside the resolved disk.
function invert(deg,rho) {
  if(deg===0||Math.abs(deg)===45||Math.abs(deg)===90)return deg*pi/180
  let l=0,h=pi/2
  const target=Math.abs(deg)*pi/180
  for(let i=0;i<54;i++) {
    const t=(l+h)/2
    const bond=v=>v*Math.sqrt(1-(rho*v)**2)
    if(Math.atan2(bond(Math.sin(t)),bond(Math.cos(t)))<target)l=t
    else h=t
  }
  return Math.sign(deg)*(l+h)/2
}
