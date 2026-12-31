"use strict";
// Symmetric plate. u = Im(k_z/host_k), h = core kz/host_k.
// r = sin(D h)/sin(2 atan(f u/h) - D h). For extraordinary waves
// h uses the axial index and D includes the transverse/axial ratio.
module.exports=function modes(layer,host,k) {
  const n=layer.n/host;
  const roots=[];
  for(const tm of [false,true]) {
    const b=tm?(layer.n_z??layer.n)/host:n;
    const f=tm?n*b:1,D=k*layer.thickness_nm*(n/b),U=Math.sqrt((b-1)*(b+1));
    if(!(D*U>0&&D*U<=64)) throw Error("require resolved optical plate thickness up to 64 rad");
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
  roots.sort((a,b)=>a.u-b.u);
  // TE and TM poles can coincide. Integrate their combined residue once.
  return roots;
};

// Subtract each simple pole on its local interval, integrate its
// principal value exactly, then include the outgoing +i pi residue.
// The visitor receives a complex weight and the residue-only transfer.
module.exports.tail=function tail(stack,integrate,N,H,visit) {
  const modes=[];
  for(const mode of stack.modes) {
    if(modes.at(-1)?.u===mode.u) modes.at(-1).group.push(mode);
    else modes.push({u:mode.u,group:[mode]});
  }
  const last=modes.at(-1).u;
  const stop=last+1;
  for(const [i,mode] of modes.entries()) {
    const a=i?(modes[i-1].u+mode.u)/2:stack.tailStart;
    const b=modes[i+1]?(modes[i+1].u+mode.u)/2:stop;
    let pv=Math.log((b-mode.u)/(mode.u-a));
    // Resolve the rear light line with a quadratic map in the first panel.
    const transform=!i&&a>0;
    integrate(transform?Math.sqrt(b-a):b-a,N,(t,W)=>{
      const u=a+(transform?t*t:t);
      if(transform) W*=2*t;
      if(Math.abs(u-mode.u)<1e-11) throw Error("unresolved plate quadrature node");
      visit(u,[W,0]);
      pv-=W/(u-mode.u);
    });
    for(const pole of mode.group) visit(mode.u,[pv,Math.PI],pole);
  }
  integrate(Math.asinh(40/H),N,(t,W)=>visit(stop+Math.sinh(t),[W*Math.cosh(t),0]));
};
