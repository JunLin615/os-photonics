"use strict";
// Lossless layers, ordered from the patch to the incident objective.
// Transfer E_s or H_p and the associated tangential conjugate field
// from back to front. Scale out exp(Im(kz)*d) in each layer.
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const scale=([a,b],v)=>[a*v,b*v];
const one=[1,0],zero=[0,0];
module.exports=function stack(input,k,m) {
  const layers=input.support_layers;
  if(layers===undefined) return null;
  const host=input.background_n??1;
  if(!input.glass_pupil||!(m>1)||!Array.isArray(layers)||!layers.length||
     layers.some(l=>!l||!(Number.isFinite(l.n)&&l.n>0&&l.n<=input.substrate_n&&
       (l.n_z===undefined||(Number.isFinite(l.n_z)&&l.n_z>0&&l.n_z<=input.substrate_n))&&
       Number.isFinite(l.thickness_nm)&&l.thickness_nm>0)))
    throw Error("focused layers require denser incident medium, transparent n <= substrate_n and positive thickness_nm");
  const depth=layers.reduce((sum,l)=>sum+l.thickness_nm,0);
  function at(w,v,q) {
    function channel(p) {
      let attenuation=1;
      const blocks=layers.map(({n,n_z=n,thickness_nm})=>{
        const a=n/host,h=k*thickness_nm,b=p?n_z/host:a;
        const d=(b-q)*(b+q)*(a/b)**2;
        const z=Math.sqrt(Math.abs(d)),t=h*z;
        let c,u;
        if(d>=0) {
          c=[Math.cos(t),0];
          u=[0,z?-Math.sin(t)/z:-h];
        } else {
          attenuation*=Math.exp(-t);
          c=[(1+Math.exp(-2*t))/2,0];
          u=[0,Math.expm1(-2*t)/(2*z)];
        }
        return {c,u,d,a};
      });
      let A=one,B=zero,C=zero,D=one;
      for(const {c,u,d,a} of blocks) {
        const f=p?a*a:1,b=scale(u,f),g=scale(u,d/f);
        [A,B,C,D]=[add(mul(A,c),mul(B,g)),add(mul(A,b),mul(B,c)),
                   add(mul(C,c),mul(D,g)),add(mul(C,b),mul(D,c))];
      }
      const Y=p?scale(v,1/(m*m)):v;
      const left=mul(w,add(A,mul(B,Y))),right=add(C,mul(D,Y));
      const back=mul(Y,add(D,mul(w,B))),front=add(C,mul(w,A));
      const [x,y]=add(left,right),inv=scale([x,-y],1/(x*x+y*y));
      return [mul(sub(left,right),inv),scale(mul(sub(back,front),inv),p?-1:1),
        scale(mul(w,inv),2*attenuation/(p?m:1)),scale(mul(v,inv),2*attenuation/(p?m:1))];
    }
    const [rs,bs,ds,ts]=channel(false),[rp,bp,dp,tp]=channel(true);
    return {rs,rp,bs,bp,ds,dp,ts,tp};
  }
  return {at,depth};
};
