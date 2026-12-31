"use strict";
// Symmetric plate. u = Im(k_z/host_k), h = core kz/host_k.
// r = sin(D h)/sin(2 atan(f u/h) - D h), f = 1 (s), n² (p).
module.exports=function modes(layer,host,k) {
  const n=layer.n/host,D=k*layer.thickness_nm,U=Math.sqrt((n-1)*(n+1));
  if(!(D*U>0&&D*U<=64)) throw Error("require resolved optical plate thickness up to 64 rad");
  const roots=[];
  for(const tm of [false,true]) {
    const f=tm?n*n:1;
    for(let order=0;order*Math.PI<D*U;order++) {
      let lo=0,hi=U;
      for(let i=0;i<60;i++) {
        const u=(lo+hi)/2,h=Math.sqrt((U-u)*(U+u));
        if(D*h>order*Math.PI+2*Math.atan2(f*u,h)) lo=u;
        else hi=u;
      }
      const u=(lo+hi)/2,h=Math.sqrt((U-u)*(U+u)),q=Math.hypot(1,u);
      const residue=2*f*u*h*h/(2*f*U*U+D*u*(h*h+f*f*u*u));
      if(!(residue>0&&u>1e-7&&h>1e-7)) throw Error("unresolved plate mode near cutoff");
      roots.push({polarization:tm?"TM":"TE",order,u,q,effective_n:host*q,residue});
    }
  }
  return roots.sort((a,b)=>a.u-b.u);
};

// Subtract each simple pole on its local interval, integrate its
// principal value exactly, then include the outgoing +i pi residue.
// The visitor receives a complex weight and the residue-only transfer.
module.exports.tail=function tail(stack,integrate,N,H,visit) {
  const modes=stack.modes,last=modes.at(-1).u;
  const stop=last+1;
  for(const [i,mode] of modes.entries()) {
    const a=i?(modes[i-1].u+mode.u)/2:0;
    const b=modes[i+1]?(modes[i+1].u+mode.u)/2:stop;
    let pv=Math.log((b-mode.u)/(mode.u-a));
    integrate(b-a,N,(t,W)=>{
      const u=a+t;
      if(Math.abs(u-mode.u)<1e-11) throw Error("unresolved plate quadrature node");
      visit(u,[W,0]);
      pv-=W/(u-mode.u);
    });
    visit(mode.u,[pv,Math.PI],mode);
  }
  integrate(Math.asinh(40/H),N,(t,W)=>visit(stop+Math.sinh(t),[W*Math.cosh(t),0]));
};
