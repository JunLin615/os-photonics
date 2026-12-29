'use strict';
const rectbound=require('../os_photonics/rectbound.cjs');
function check(ok) { if (!ok) throw Error('unexpected open-guide result'); }
function near(x,y,t=1e-8) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const input={wavelength_nm:1550,n_core:3.48,n_clad:1.44,core_nm:[500,220],
  box_nm:[1100,820],polarization:'Ex'};
const r=rectbound(input);

const f=r.fine;
check(r.status==='bound_witness' && f.rayleigh_ratio<1 && f.witness_n_eff>input.n_clad);
check(f.n_eff<r.slab_upper_n_eff && r.basis_delta>0 && r.scale_delta>0.04);
const swap=rectbound({...input,box_nm:undefined,core_nm:[220,500],polarization:'Ey'});
near(swap.fine.n_eff,f.n_eff);
const h=rectbound({...input,degree:10,box_nm:undefined});
check(h.fine.n_eff>f.n_eff);
near(h.base.n_eff,f.n_eff);

// A thin PEC box imitates a slab. Its index exceeds even the
// enclosing open slab upper bound, despite being above cladding.
const falsePositive=rectbound({...input,n_core:1.8,degree:6,
  polarization:'Ey',box_nm:[1800,260]});
check(falsePositive.status==='no_witness' && falsePositive.box.above_cladding &&
      falsePositive.box.exceeds_slab_bound);
check(rectbound({...input,n_core:1.44}).status==='no_witness');

// Independent real-space quadrature with Hermite ODE second derivatives.
// Integrate all four quadrants by symmetry and split at each interface.
const k=2*Math.PI/input.wavelength_nm;
function nodes(axis) {
  const scale=f.scale_nm[axis],cut=input.core_nm[axis]/(2*scale);
  const values=[];
  for (const [a,b,steps] of [[0,cut,48],[cut,9,240]]) {
    for (let i=0;i<=steps;i++) {
      const x=a+(b-a)*i/steps,v=[Math.PI**(-0.25)*Math.exp(-x*x/2)];
      for (let j=1;j<=f.degree;j++)
        v.push(Math.sqrt(2/j)*x*v[j-1]-Math.sqrt((j-1)/j)*(v[j-2]||0));
      values.push({v,inside:a===0,w:(b-a)/(3*steps)*(i===0||i===steps?1:i%2?4:2),
        d:v.map((p,j)=>(Math.sqrt(2*j)*(v[j-1]||0)-x*p)/(k*scale)),
        dd:v.map((p,j)=>(x*x-2*j-1)*p/(k*scale)**2)});
    }
  }
  return values;
}
const ys=nodes(1);
let num=0,den=0,flux=0,energy=0;
for (const x of nodes(0)) for (const y of ys) {
  let A=0,B=0,C=0,X=0,Y=0,Z=0;
  for (const {m,n,Hx,Hy} of f.H_series_A_m) {
    const a=Hx/f.n_eff,b=Hy/f.n_eff;
    A+=a*x.v[m]*y.v[n];
    B+=b*x.v[m]*y.v[n];
    C+=a*x.d[m]*y.v[n]+b*x.v[m]*y.d[n];
    X+=a*x.d[m]*y.d[n]+b*x.v[m]*y.dd[n];
    Y-=a*x.dd[m]*y.v[n]+b*x.d[m]*y.d[n];
    Z+=b*x.d[m]*y.v[n]-a*x.v[m]*y.d[n];
  }
  const eps=(x.inside && y.inside?input.n_core:input.n_clad)**2;
  const w=x.w*y.w,s=f.witness_n_eff**2;
  num+=w*((X-s*B)**2+(Y+s*A)**2+s*Z*Z)/eps;
  den+=w*(s*(A*A+B*B)+C*C);
  const t=f.n_eff**2;
  energy+=w*(t*(A*A+B*B)+C*C+((X-t*B)**2+(Y+t*A)**2+t*Z*Z)/eps);
  flux+=w*f.n_eff*((Y+f.n_eff**2*A)*A-(X-f.n_eff**2*B)*B)/eps;
}
near(energy/(2*flux),f.energy_group_index,1e-5);
near(num/den,f.rayleigh_ratio,1e-6);
near(flux*4*376.730313668*f.scale_nm[0]*f.scale_nm[1]*1e-18/2,1,1e-6);
for (const bad of [{degree:3},{scale_nm:[1,5]},{n_core:1}]) {
  let failed=false;
  try {rectbound({...input,...bad});} catch {failed=true;}
  check(failed);
}
