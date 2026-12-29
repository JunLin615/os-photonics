'use strict';
const rectvector=require('../os_photonics/rectvector.cjs');
function check(ok) { if (!ok) throw Error('unexpected rectangular guide result'); }
function near(x,y,t=1e-8) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const input={wavelength_nm:1000,spacing_nm:250,n_core:2,n_clad:1.45,
  core_cells:[3,1],padding_cells:[2,2]};
const r=rectvector(input);

const [ex,ey]=r.sectors;
check(ex.fine.n_eff>ey.fine.n_eff && ex.edge_match.order===1 && ey.edge_match.order===0);
for (const s of r.sectors) {
  check(s.fine.residual<1e-9 && s.fine.above_cladding);
  check(s.basis_delta_n_eff>0.01 && s.window_delta_n_eff<0);
  check(s.edge_match.purity>0.999999 && Math.abs(s.edge_match.edge_minus_fine)>0.04);
  near(s.fine.power_W,1);
}

// Independent real-space midpoint integration of the returned magnetic
// series. Reconstruct transverse E from curl H, then integrate Poynting.
function flux(s,sub) {
  const [w,h]=r.box_nm;
  const b=s.fine.n_eff,k=2*Math.PI/input.wavelength_nm;
  const terms=s.fine.H_series_A_m.map(({m,n,A,B,C})=>{
    const a=m*Math.PI/w,d=n*Math.PI/h,scale=Math.sqrt((m?2:1)*(n?2:1));
    return {a,d,A:A*scale,B:B*scale,C:C*scale};
  });
  let p=0;
  for (let j=0;j<5*sub;j++) for (let i=0;i<7*sub;i++) {
    const x=(i+0.5)*250/sub,y=(j+0.5)*250/sub;
    let hx=0,hy=0,dx=0,dy=0;
    for (const {a,d,A,B,C} of terms) {
      const u=Math.sin(a*x)*Math.cos(d*y),v=Math.cos(a*x)*Math.sin(d*y);
      hx+=A*u; hy+=B*v; dx-=C*a*u; dy-=C*d*v;
    }
    const index=x>500 && x<1250 && y>500 && y<750 ? 2 : 1.45;
    const ex=376.730313668*(b*hy-dy/k)/index**2;
    const ey=376.730313668*(dx/k-b*hx)/index**2;
    p+=(ex*hy-ey*hx)/2*(250e-9/sub)**2;
  }
  return p;
}
for (const s of r.sectors) {
  const coarse=flux(s,4),fine=flux(s,8);
  near((4*fine-coarse)/3,1,0.001);
}

// At vanishing contrast, the exact TE01/10 box cutoffs are independent
// of the number of harmonics and do not follow finite-difference dispersion.
const uniform=rectvector({...input,harmonics:3,n_core:1.45});
uniform.sectors.forEach((s,i)=>{
  const dim=uniform.box_nm[1-i];
  near(s.fine.n_eff**2,1.45**2-(1000/(2*dim))**2);
  near(s.basis_delta_n_eff,0);
  check(!s.fine.above_cladding);
});
// First variation of beta^2/k0^2 is the dielectric perturbation
// weighted by the unperturbed TE electric intensity in the core.
const eps=1e-5;
const weak=rectvector({...input,harmonics:3,n_core:Math.sqrt(1.45**2+eps)});
weak.sectors.forEach((s,i)=>{
  const f=i?3/7:1/5,g=i?1/5:3/7;
  const derivative=(s.fine.n_eff**2-uniform.sectors[i].fine.n_eff**2)/eps;
  near(derivative,(f+Math.sin(Math.PI*f)/Math.PI)*g,1e-5);
});
for (const bad of [{n_core:0},{padding_cells:[0,1]},{harmonics:9}]) {
  let failed=false;
  try {rectvector({...input,...bad});} catch {failed=true;}
  check(failed);
}
