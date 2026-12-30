"use strict";

// Integral of Im(epsilon) k0 |E|² using the two waves at their
// respective entrance faces. Divide by incident admittance for a
// unit tangential field, or supply power-normalized fields directly.
module.exports = function layerLoss(n,q,kd,forward,backward,sx,polarization,near=false) {
  if (n[1]===0 || kd===0) return 0;
  const u=q[0]*kd, v=q[1]*kd;
  const self=v===0 ? 1 : -Math.expm1(-2*v)/(2*v);
  const decay=Math.exp(-v);
  const cross=decay*(u===0 ? 1 : Math.sin(u)/u);
  let remainder=self-Math.abs(cross);
  if (Math.max(Math.abs(u),v)<0.1) {
    // exp(-v) [sinhc(v) - sinc(u)] at a standing-wave node.
    const f=x=>x*(1/6+x*(1/120+x*(1/5040+x*(1/362880+x/39916800))));
    remainder=decay*(f(v*v)-f(-u*u));
  }
  const [a,b]=forward, [c,d]=backward;
  const base=remainder*(a*a+b*b+c*c+d*d);
  function mean(sign) {
    const x=a+sign*c, y=b+sign*d;
    return base+Math.abs(cross)*(x*x+y*y);
  }
  const sign=cross>=0?1:-1;
  const axial=polarization==="p" ? sx*sx/(q[0]*q[0]+q[1]*q[1]) : 0;
  let integral=mean(sign)+axial*mean(-sign);
  if(near){
    // Weight by 1-z/d. Integrate the centered odd part separately.
    const asym=v<.01 ? v*(1/6+v*(-1/6+v*(1/10+v*(-2/45+v*(1/63-v/210)))))
      : (self-(self-decay*decay)/v)/2;
    const slope=Math.abs(u)<.01 ? u*(-1/3+u*u*(1/30+u*u*(-1/840+u*u/45360)))
      : (Math.cos(u)-Math.sin(u)/u)/u;
    integral=integral/2+(1+axial)*asym*((a-c)*(a+c)+(b-d)*(b+d))
      -(1-axial)*decay*slope*(b*c-a*d);
  }
  return 2*n[0]*n[1]*kd*integral;
};
