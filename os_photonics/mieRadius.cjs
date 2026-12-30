'use strict'
// Complex affine forms [real,imag,remainder,dx_re,dx_im,dm_re,dm_im].
// The real radius and complex index increments have unit bounds.
const size=z=>Math.hypot(z[0],z[1])
const width=z=>z[2]+Math.hypot(z[3],z[4])+Math.hypot(z[5],z[6])
const fixed=(a,b=0)=>[a,b,0,0,0,0,0]
function mul(a,b){
  const out=[a[0]*b[0]-a[1]*b[1],a[1]*b[0]+a[0]*b[1],
    size(a)*b[2]+size(b)*a[2]+width(a)*width(b)]
  for(const j of [3,5])out.push(a[0]*b[j]-a[1]*b[j+1]+b[0]*a[j]-b[1]*a[j+1],
    a[0]*b[j+1]+a[1]*b[j]+b[0]*a[j+1]+b[1]*a[j])
  return out
}
const add=(a,b)=>a.map((v,i)=>v+b[i])
const scale=(z,t)=>z.map((v,i)=>v*(i===2?Math.abs(t):t))
const one=fixed(1)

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
  const last=size(term)+width(term)
  // Ratio <= 1/64 from term 33 on. Include the derivative weights.
  p[2]+=last/63
  d[2]+=last*2
  return [p,d]
}

function coefficientErrors(x,M,terms,affine=false){
  const eps=mul(M,M),z=mul(x,M)
  let lead=x
  return terms.map(({l,a,b})=>{
    lead=scale(mul(lead,mul(x,x)),1/((2*l-1)*(2*l+1)))
    const [p,d]=functions(l,z,false),[q,e]=functions(l,x,false),[r,f]=functions(l,x,true)
    function error(w,ref){
      const h=1+1/l
      const A=scale(mul(lead,add(mul(mul(w,p),e),scale(mul(q,d),-1))),h)
      const B=add(mul(mul(w,p),f),scale(mul(r,d),h))
      const den=add(A,mul(fixed(0,1),B))
      if(affine){
        if(!(size(den)>width(den)))return null
        // Match constant and linear terms, then bound the residual
        // of the quotient identity against the full denominator.
        const inv=scale(fixed(den[0],-den[1]),1/size(den)**2)
        const first=mul(add(A,scale(mul(fixed(...ref),den),-1)),inv)
        const q=[...ref,0,...first.slice(3)]
        const residual=add(A,scale(mul(q,den),-1))
        q[2]=(size(residual)+width(residual))/(size(den)-width(den))
        if(!q.every(Number.isFinite))return null
        return {center:q.slice(0,2),radius:q.slice(3,5),index:q.slice(5),error:q[2]}
      }
      const res=add(A,scale(mul(fixed(...ref),den),-1))
      return size(den)>width(den)?(size(res)+width(res))/(size(den)-width(den)):Infinity
    }
    return [error(eps,a),error(one,b)]
  })
}

module.exports=function enclose(request,k,m,L,I,counter,at){
  const {radius_nm:range,panels,index_radius=0}=request??{}
  const M=[...m,0,0,0,index_radius,0]
  if(!(Number.isFinite(index_radius)&&index_radius>=0&&index_radius<m[0]&&
    Object.keys(request??{}).every(k=>['radius_nm','panels','index_radius'].includes(k))&&Array.isArray(range)&&range.length===2&&range.every(x=>Number.isFinite(x)&&x*k>=1e-4)&&
    range[0]*k*(Math.hypot(...m)-index_radius)>=1e-6&&range[0]<range[1]&&range[1]*k*Math.max(1,Math.hypot(...m)+index_radius)<=4&&L<=16&&
    Number.isInteger(panels)&&panels>=1&&panels<=256))
    throw Error('Use passive index uncertainty and increasing radius interval, sizes <=4, <=16 orders and 1..256 panels')
  const [lo,hi]=range,half=(hi-lo)/(2*panels)
  const q=1+Math.hypot(...counter),factor=I*1e-18/299792458
  let low=Infinity,high=-Infinity,maxError=0
  for(let i=0;i<panels;i++){
    const center=lo+(2*i+1)*half
    const {terms,channel}=at(center)
    let extinction=0,area=0
    coefficientErrors([k*center,0,0,k*half,0,0,0],M,terms).forEach(([a,b],j)=>{
      const weight=2*Math.PI*(2*j+3)*q*q/(k*k)
      extinction+=weight*(a+b)
      area+=weight*(a*a+b*b)
    })
    const s=Math.sqrt(channel.scattering_nm2),e=Math.sqrt(area)
    const tail=require('./mieTail.cjs')(k*(center+half),m,L,k,
      {irradiance_W_m2:I,scattering_nm2:(s+e)**2,longitudinal_N:0},counter,index_radius)
    const error=factor*(extinction+e*(2*s+e))+tail.force_N
    if(!Number.isFinite(error)||!Number.isFinite(channel.longitudinal_N))return {status:'unresolved',radius_nm:range,panels,index_radius}
    maxError=Math.max(maxError,error)
    low=Math.min(low,channel.longitudinal_N-error)
    high=Math.max(high,channel.longitudinal_N+error)
  }
  return {status:'bounded',radius_nm:range,panels,index_radius,force_N:[low,high],max_error_N:maxError,
    sign:low>0?'positive':high<0?'negative':'unresolved'}
}

module.exports.affine=function affine(request,k,x,m,terms){
  const {radius_error_nm:dr,index_radius:dn}=request??{}
  const hi=x+k*dr, L=terms.length
  if(!([dr,dn].every(v=>Number.isFinite(v)&&v>=0)&&x-k*dr>=1e-4&&
       dn<m[0]&&dn<=m[1]&&hi*Math.max(1,Math.hypot(...m)+dn)<=4&&L<=16&&
       Object.keys(request).every(s=>['radius_error_nm','index_radius'].includes(s))))
    throw Error('Use passive index disk, positive radius, sizes <=4 and <=16 orders')
  const pairs=coefficientErrors([x,0,0,k*dr,0,0,0],[...m,0,0,0,dn,0],terms,true)
  if(pairs.some(pair=>pair.includes(null)))return {status:'unresolved'}
  // The existing tail bound uses the same majorant for electric and
  // magnetic terms. The angular sum needs no power normalization.
  const tail=require('./mieTail.cjs')(hi,m,L,k,
    {irradiance_W_m2:1,scattering_nm2:0,longitudinal_N:0},[0,0],dn)
  if(tail.status!=='bounded')return {status:'unresolved'}
  const h=2*L+3
  return {status:'bounded',radius_error_nm:dr,index_radius:dn,
    terms:pairs.map(([a,b],i)=>({l:i+1,a,b})),
    amplitude_tail:2*h*tail.coefficient/(1-(hi/h)**2)}
}
