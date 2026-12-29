'use strict';
const bend=require('../os_photonics/bend.cjs');
const pi=Math.PI;
const check=ok => { if (!ok) throw Error('BPM check failed'); };
const near=(a,b,e=1e-11) => { if (!(Math.abs(a-b)<e)) throw Error(a+' vs '+b); };
const grid=(nx,ny,f) => Array.from({length:ny},(_,j) =>
  Array.from({length:nx},(_,i) => f(i,j)));
const base={wavelength_nm:1000,n_clad:1.45,spacing_nm:500,max_step_nm:500};
const beta=2*pi*base.n_clad/base.wavelength_nm;
const uniform=(index_grid,z_nm) => [{z_nm:0,index_grid},{z_nm,index_grid}];

// A discrete Dirichlet eigenwave with different x and y frequencies.
const nx=13, ny=9, ax=2*pi/(nx+1), ay=pi/(ny+1), z=10000;
const sine=grid(nx,ny,(i,j) => [0,Math.sin(ax*(i+1))*Math.sin(ay*(j+1))]);
const incident=sine.map(row => row.map(([,v]) => [v,0]));
const n=1.46;
const s=bend({...base,slices:uniform(grid(nx,ny,()=>n),z),incident,target:sine,refine:true});
const ratio=base.max_step_nm/(4*beta*base.spacing_nm**2);
const phi=beta*z/2*((n/base.n_clad)**2-1)
  -2*s.steps*[ax,ay].reduce((sum,t)=>sum+Math.atan(4*ratio*Math.sin(t/2)**2),0);
near(s.overlap_amplitude[0],Math.sin(phi));
near(s.overlap_amplitude[1],-Math.cos(phi));
near(s.output_fraction,1);
near(s.energy_residual,0);
near(s.overlap_fraction,1);

// Compare spatial refinement at one Rayleigh length with the paraxial
// analytic field exp(-rho²/(1+i))/(1+i) under exp(-i omega t).
function free(size,h,distance,absorber_cells=0) {
  const w=2000, L=beta*w*w/2;
  const field=q => grid(size,size,(i,j) => {
    const t=((i-(size-1)/2)**2+(j-(size-1)/2)**2)*(h/w)**2/(1+q*q);
    const a=Math.exp(-t), angle=q*t-Math.atan(q);
    return [a*Math.cos(angle),a*Math.sin(angle)];
  });
  return bend({...base,spacing_nm:h,max_step_nm:250,
    slices:uniform(grid(size,size,()=>base.n_clad),distance*L),
    incident:field(0),target:field(distance),absorber_cells,
    edge_attenuation_per_nm:absorber_cells ? 0.0004 : 0});
}
const coarse=free(33,500,1), fine=free(65,250,1);
check(1-fine.overlap_fraction<(1-coarse.overlap_fraction)/8);
check(fine.overlap_fraction>0.9999);
const narrow=free(25,500,3,4), wide=free(49,500,3,4);
near(narrow.output_fraction+narrow.absorbed_fraction,1);
check(narrow.absorbed_fraction>0.1 && wide.absorbed_fraction<narrow.absorbed_fraction/10);
check(wide.overlap_fraction>narrow.overlap_fraction);

// Shift the index distribution while retaining the full transverse field.
const core = offset => Array.from({length:15},(_,j) =>
  Array.from({length:15},(_,i) => Math.hypot(i-7-offset,j-7)<4 ? 1.47 : 1.45));
const r = bend({wavelength_nm:1000,n_clad:1.45,spacing_nm:500,max_step_nm:500,
  slices:[{z_nm:0,index_grid:core(0)},{z_nm:50000,index_grid:core(1)}],refine:true});

check(r.overlap_fraction>0.95 && r.overlap_fraction<0.99);
near(r.energy_residual,0);
check(r.refined.envelope_l2_delta<1e-3);
const straight=bend({...base,slices:uniform(core(0),z),max_step_nm:125});
const b=straight.input_mode.beta_rad_m*1e-9;
const paraxial=(b*b-beta*beta)*z/(2*beta);
near(straight.overlap_amplitude[0],Math.cos(paraxial),2e-5);
near(straight.overlap_amplitude[1],Math.sin(paraxial),2e-5);
for (const invalid of [{absorber_cells:2},{max_step_nm:0},{target:[]},
    {slices:uniform(core(0),0)},{slices:uniform(grid(8,8,()=>2),z)}]) {
  let failed=false;
  try { bend({...base,slices:uniform(core(0),z),...invalid}); } catch { failed=true; }
  check(failed);
}
