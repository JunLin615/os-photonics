"use strict"
const pi=Math.PI
function check(ok,msg){if(!ok)throw Error(msg)}
const range=(b,min)=>Array.isArray(b)&&b.length===2&&b.every(Number.isFinite)&&b[0]>=min&&b[0]<=b[1]
const sq=x=>x*x
const product=([a,b],[c,d])=>[Math.min(a*c,a*d,b*c,b*d),Math.max(a*c,a*d,b*c,b*d)]
// U_{N-1}(cosh g), lower bound. Avoid overflow in a deep stop band.
function logU(n,x){
  if(x===1)return Math.log(n)
  const g=Math.acosh(x)
  return (n-1)*g+Math.log(-Math.expm1(-2*n*g))-Math.log(-Math.expm1(-2*g))
}
module.exports=function pairband({source,low_n:l,high_n:h,pairs,design_nm:w,
  range_deg:angles,high_scale:H,low_scale:L,polarization,bands_nm:bands,layer_radius_nm:r=0}){
  check(typeof source==="string"&&source.trim()&&[l,h,w].every(Number.isFinite)&&
    l>=.1&&l<h&&h<=10&&w>0&&Number.isInteger(pairs)&&pairs>=1&&pairs<=10000&&
    range(angles,0)&&angles[1]<89&&[H,L].every(b=>range(b,.1)&&b[1]<=2)&&
    ["s","p"].includes(polarization)&&Array.isArray(bands)&&bands.length&&bands.length<=8192,
    "Require lossless ordered indices, scales, angles, s or p and bands")
  check(Number.isFinite(r)&&r>=0&&r<=Math.min(w*H[0]/(4*h),w*L[0]/(4*l)),
    "Independent layer radius exceeds nominal thickness")
  const ratio=h/l
  function cosines(r){
    return angles.slice().reverse().map(a=>Math.sqrt(1-sq(Math.sin(pi*a/180)/r)))
  }
  const high=cosines(ratio),low=cosines(1)
  // c_H/c_L increases with angle. For p, the ratio can cross unity.
  const Y=low.map((c,i)=>ratio*(polarization==="s"?high[i]/c:c/high[i]))
  const end=Y.map(y=>(y+1/y)/2)
  const amin=Math.min(...Y)<=1&&Math.max(...Y)>=1?1:Math.max(1,Math.min(...end)-1e-14)
  const amax=Math.max(...end)+1e-14
  return {source,polarization,pairs,admittance_ratio:Y,
    bands:bands.map(b=>{
      check(range(b,0)&&b[0]>0,"Expected positive wavelength interval")
      function phase(c,f){
        const [u,v]=c.map((x,i)=>pi/2*x*f[i]*w/b[1-i])
        check(u>0&&v<pi,"Require phases in (0,pi)")
        const s=[Math.sin(u),Math.sin(v)]
        return {cos:[Math.cos(v),Math.cos(u)],sin:[Math.min(...s),u<=pi/2&&v>=pi/2?1:Math.max(...s)]}
      }
      const d=phase(high,H),e=phase(low,L)
      const c=product(d.cos,e.cos),s=product(d.sin,e.sin)
      const x=[c[0]-amax*s[1]-1e-13,c[1]-amin*s[0]+1e-13]
      const F=[(amin*amin-1)*sq(d.sin[0]),(amax*amax-1)*sq(d.sin[1])]
      const far=Math.max(...x.map(Math.abs)),near=Math.max(0,x[0],-x[1])
      // For |x|<=1, |U| <= min(N,1/sqrt(1-x²)). Beyond an edge
      // magnitude is monotone, and equals N at the edge.
      const highLog=far>1?logU(pairs,far):Math.log(Math.min(pairs,1/Math.sqrt(1-far*far)))
      const lo=1/(1+Math.exp(Math.log(F[1])+2*highLog))
      const hi=near<1||F[0]===0?1:1/(1+Math.exp(Math.log(F[0])+2*logU(pairs,near)))
      const nominal=[Math.max(0,lo-1e-11),Math.min(1,hi+1e-11)]
      if(!r)return {range_nm:b,half_trace:x,T:nominal}
      // At each fixed physical setting normalize M^j by exp(jg).
      // Bound every unperturbed run between two error factors.
      const lowG=near>1?Math.acosh(near):0,highG=far>1?Math.acosh(far):0
      const edge=Math.sqrt(F[1])
      const m=edge*(far<1?Math.min(pairs,1/Math.sqrt(1-far*far)):pairs)
      let C=Math.hypot(1,m)+m
      if(lowG>0)C=Math.min(C,Math.max(1,edge/Math.sinh(lowG)))
      const step=Math.max(...Y,...Y.map(v=>1/v))*2*pi*r*(h*high[1]+l*low[1])/b[0]
      const error=C*Math.expm1(pairs*Math.log1p(C*step*Math.exp(-lowG)))
      // Scaled stop-band U is a decreasing sum of positive exponentials.
      const U=g=>g===0?pairs:-Math.expm1(-2*pairs*g)/(2*Math.sinh(g))
      const min=near>=1?Math.max(0,Math.sqrt(F[0])*U(highG)-error):0
      const max=Math.min(m,edge*U(lowG))+error
      const power=(v,g)=>v===0?1:1/(1+Math.exp(2*(Math.log(v)+pairs*g)))
      const lower=Math.max(0,power(max,highG)-1e-10)
      const upper=Math.min(1,power(min,lowG)+1e-10)
      return {range_nm:b,half_trace:x,nominal,T:[Math.min(lower,nominal[0]),Math.max(upper,nominal[1])],
        scaled_error:Number.isFinite(error)?error:null}
    })}
}
