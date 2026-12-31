"use strict";
// Real state (U,V) with V = conjugate tangential field / i. At the
// lower outgoing face V=v U (TM uses v/m²). The upper outgoing condition is V=-u U.
// Lift atan2(-V,U) continuously, splitting oscillatory steps below pi.
// Sturm comparison counts all roots, including closely spaced doublets.
module.exports=function stackModes(layers, host, k, m=1) {
  const start=Math.sqrt((m-1)*(m+1));
  const roots=[];
  for(const tm of [false,true]) {
    const profile=layers.slice().reverse().map(layer=>{
      const n=layer.n/host,b=tm?(layer.n_z??layer.n)/host:n;
      return {B:(b-1)*(b+1),ratio:(n/b)**2,f:tm?n*n:1,L:k*layer.thickness_nm};
    });
    const cap=Math.sqrt(Math.max(...profile.map(l=>l.B)));
    if(!(cap>0&&profile.reduce((sum,l)=>sum+l.L*Math.sqrt(l.ratio)*cap,0)<=64))
      throw Error("require resolved stack optical depth up to 64 rad");
    function shoot(u) {
      const v=Math.sqrt((u-start)*(u+start)),g=tm?m*m:1;
      // The threshold shot only supplies the phase, never a derivative.
      let x=1,y=v/g,dx=0,dy=v?u/(g*v):0,angle=-Math.atan(y);
      for(const {B,ratio,f,L} of profile) {
        const d=ratio*(B-u*u),dd=-2*ratio*u;
        const z=Math.sqrt(Math.abs(d)),count=Math.max(1,Math.ceil(L*z)),h=L/count,t=h*z;
        const c=d>=0?Math.cos(t):Math.cosh(t);
        const s=z?(d>=0?Math.sin(t):Math.sinh(t))/z:h;
        const dc=-h*s*dd/2,ds=dd*(t<1e-4?h**3*(-1/6+d*h*h/60):(h*c-s)/(2*d));
        for(let j=0;j<count;j++) {
          const a=c*x+f*s*y,b=c*y-d*s*x/f;
          const da=c*dx+dc*x+f*(s*dy+ds*y);
          const db=c*dy+dc*y-(d*s*dx+(dd*s+d*ds)*x)/f;
          angle+=Math.atan2(y*a-x*b,x*a+y*b);
          const length=Math.hypot(a,b);
          x=a/length;y=b/length;
          // The same scalar rescales both the state and its derivative.
          // Terms parallel to the state cancel at a root.
          dx=da/length;dy=db/length;
        }
      }
      return {phase:angle-Math.atan(u),residual:u*x+y,derivative:x+u*dx+dy,numerator:u*x-y};
    }
    const maxPhase=shoot(start).phase;
    for(let order=0;order*Math.PI<maxPhase;order++) {
      let lo=start,hi=cap;
      for(let j=0;j<60;j++) {
        const mid=(lo+hi)/2;
        if(shoot(mid).phase>order*Math.PI) lo=mid;
        else hi=mid;
      }
      const u=(lo+hi)/2,q=Math.hypot(1,u),pole=shoot(u);
      const residue=pole.numerator/pole.derivative;
      if(!(Number.isFinite(residue)&&residue>0&&u-start>1e-7&&
           Math.abs(pole.residual)<1e-8*Math.abs(pole.numerator)))
        throw Error("unresolved guided stack mode");
      roots.push({polarization:tm?"TM":"TE",order,u,q,effective_n:host*q,residue});
    }
  }
  if(!roots.length&&!start) throw Error("unresolved guided stack spectrum");
  return roots.sort((a,b)=>a.u-b.u);
};

module.exports.solve=function solve({layers,wavelength_nm,host_n=1,rear_n=host_n}) {
  const positive=x=>Number.isFinite(x)&&x>0;
  if(!positive(wavelength_nm)||!positive(host_n)||!positive(rear_n)||rear_n<host_n||!Array.isArray(layers)||!layers.length||
     !layers.every(l=>l&&positive(l.thickness_nm)&&positive(l.n)&&l.n>=host_n&&
       (l.n_z===undefined||positive(l.n_z)&&l.n_z>=host_n))||
     !layers.some(l=>l.n>rear_n&&(l.n_z??l.n)>rear_n))
    throw Error("use positive thicknesses and transparent guiding layers above the rear index");
  return {status:"computed",modes:module.exports(layers,host_n,2*Math.PI*host_n/wavelength_nm,rear_n/host_n)};
};
