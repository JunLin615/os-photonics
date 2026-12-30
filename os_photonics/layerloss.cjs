"use strict";

// Integral of Im(epsilon) k0 |E|² using the two waves at their
// respective entrance faces. Divide by incident admittance for a
// unit tangential field, or supply power-normalized fields directly.
module.exports = function layerLoss(n,q,kd,forward,backward,sx,polarization) {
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
  const axial=polarization==="p" ? sx*sx/(q[0]*q[0]+q[1]*q[1])*mean(-sign) : 0;
  return 2*n[0]*n[1]*kd*(mean(sign)+axial);
};
