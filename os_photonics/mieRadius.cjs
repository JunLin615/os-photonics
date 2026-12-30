'use strict'
// Disks [re, im, absolute radius]. All bounds assume real arithmetic.
const size=z=>Math.hypot(z[0],z[1])
const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[1]*b[0]+a[0]*b[1],
  size(a)*b[2]+size(b)*a[2]+a[2]*b[2]]
const add=(a,b)=>[a[0]+b[0],a[1]+b[1],a[2]+b[2]]
const scale=(z,t)=>[z[0]*t,z[1]*t,z[2]*Math.abs(t)]
const one=[1,0,0]

// Normalized Riccati function and derivative. Terms beyond order 32
// decrease at least geometrically for |mx|,x <=4 and l<=16.
function functions(l,z,irregular){
  const a=mul(z,z)
  let term=one,p=one,d=one
  for(let j=1;j<=32;j++){
    const q=irregular?2*l-2*j+1:2*l+2*j+1
    term=scale(mul(term,a),(irregular?1:-1)/(2*j*q))
    p=add(p,term)
    d=add(d,scale(term,1+(irregular?-2*j/l:2*j/(l+1))))
  }
  const last=size(term)+term[2]
  // Ratio <= 1/64 from term 33 on. Include the derivative weights.
  p[2]+=last/63
  d[2]+=last*2
  return [p,d]
}

function coefficientErrors(x,m,terms){
  const M=[...m,0],eps=mul(M,M),z=mul(x,M)
  let lead=x
  return terms.map(({l,a,b})=>{
    lead=scale(mul(lead,mul(x,x)),1/((2*l-1)*(2*l+1)))
    const [p,d]=functions(l,z,false),[q,e]=functions(l,x,false),[r,f]=functions(l,x,true)
    function error(w,ref){
      const h=1+1/l
      const A=scale(mul(lead,add(mul(mul(w,p),e),scale(mul(q,d),-1))),h)
      const B=add(mul(mul(w,p),f),scale(mul(r,d),h))
      const den=add(A,mul([0,1,0],B))
      const res=add(A,scale(mul([...ref,0],den),-1))
      return size(den)>den[2]?(size(res)+res[2])/(size(den)-den[2]):Infinity
    }
    return [error(eps,a),error(one,b)]
  })
}

module.exports=function enclose(request,k,m,L,I,counter,at){
  const {radius_nm:range,panels}=request??{}
  if(!(Array.isArray(range)&&range.length===2&&range.every(x=>Number.isFinite(x)&&x*k>=1e-4)&&
    range[0]*k*Math.hypot(...m)>=1e-6&&range[0]<range[1]&&range[1]*k*Math.max(1,Math.hypot(...m))<=4&&L<=16&&
    Number.isInteger(panels)&&panels>=1&&panels<=256))
    throw Error('Use increasing radius interval, sizes <=4, <=16 orders and 1..256 panels')
  const [lo,hi]=range,half=(hi-lo)/(2*panels)
  const q=1+Math.hypot(...counter),factor=I*1e-18/299792458
  let low=Infinity,high=-Infinity,maxError=0
  for(let i=0;i<panels;i++){
    const center=lo+(2*i+1)*half
    const {terms,channel}=at(center)
    let extinction=0,area=0
    coefficientErrors([k*center,0,k*half],m,terms).forEach(([a,b],j)=>{
      const weight=2*Math.PI*(2*j+3)*q*q/(k*k)
      extinction+=weight*(a+b)
      area+=weight*(a*a+b*b)
    })
    const s=Math.sqrt(channel.scattering_nm2),e=Math.sqrt(area)
    const tail=require('./mieTail.cjs')(k*(center+half),m,L,k,
      {irradiance_W_m2:I,scattering_nm2:(s+e)**2,longitudinal_N:0},counter)
    const error=factor*(extinction+e*(2*s+e))+tail.force_N
    if(!Number.isFinite(error)||!Number.isFinite(channel.longitudinal_N))return {status:'unresolved',radius_nm:range,panels}
    maxError=Math.max(maxError,error)
    low=Math.min(low,channel.longitudinal_N-error)
    high=Math.max(high,channel.longitudinal_N+error)
  }
  return {status:'bounded',radius_nm:range,panels,force_N:[low,high],max_error_N:maxError,
    sign:low>0?'positive':high<0?'negative':'unresolved'}
}
