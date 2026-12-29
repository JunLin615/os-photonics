'use strict';
const guide2ds=require('../os_photonics/guide2ds.cjs');
const guide2d=require('../os_photonics/guide2d.cjs');
const multiport=require('../os_photonics/multiport.cjs');
function check(ok) { if (!ok) throw Error('unexpected matrix result'); }
function near(a,b,t=1e-10) { if (!(Math.abs(a-b)<t)) throw Error(a+' vs '+b); }
const p=[1,1,1,3,3,1,1,1],q=p.slice();
q[5]=2;
const input={wavelength_nm:1000,polarization:'TE',spacing_nm:100,dz_nm:50,
  index_grid:[p,q,q,p],padding_cells:4};
const r=guide2ds(input);

check(r.channels.length===4 && r.reciprocal && r.wide.reciprocal);
check(r.unitary && r.wide.passive && !r.wide.unitary);
check(r.wide.columns[0].omitted>0.0006 && r.wide.worst_omitted_fraction>0.008);
check(r.comparison.same_channels && r.comparison.changes.length===16);
for (const result of [r,r.wide]) {
  const reconstructed=multiport(result);
  result.columns.forEach((c,i)=>{
    near(c.guided+c.omitted,1);
    near(c.input_error,0);
    near(c.flux_error,0);
    near(c.balance_error,0);
    near(c.relative_residual,0);
    result.channels.forEach((_,j)=>{
      for (let k=0;k<2;k++) near(result.S[j][i][k],reconstructed.S[j][i][k]);
    });
  });
}
// Independently pad all rows and excite one channel of the wider solve.
const wide=guide2d({...input,count:2,index_grid:input.index_grid.map(row=>
  [...Array(4).fill(1),...row,...Array(4).fill(1)])});
near(wide.guided_R+wide.guided_T,r.wide.columns[0].guided);
near(wide.right.modes[0].forward[0],r.wide.S[2][0][0]);
const through=r.comparison.changes.find(c=>c.from==='left_TE0' && c.to==='right_TE0');
near(through.power_delta,-0.00055167239243);
near(through.phase_delta_rad,-0.00033823970205);
for (const c of r.comparison.changes) {
  if (c.phase_delta_rad!==null) check(Math.abs(c.phase_delta_rad)<0.5);
}
const straight=guide2ds({...input,index_grid:[p,p,p]});
for (let j=0;j<2;++j) {
  const phi=4*Math.asin(Math.PI*input.dz_nm*straight.basis[j].n_eff/input.wavelength_nm);
  near(straight.S[j+2][j][0],Math.cos(phi));
  near(straight.S[j+2][j][1],Math.sin(phi));
}
check(straight.comparison.changes[0].phase_delta_rad===null);

// Removing cladding can remove both bound channels. No zero-filled S.
const weak=[1,1,1,1.2,1.2,1,1,1];
const lost=guide2ds({...input,index_grid:[weak,weak]});
check(lost.S===null && lost.status==='no_guided_channels' && lost.wide.channels.length===2);
check(lost.comparison.added.length===2 && !lost.comparison.same_channels);
const changed=guide2ds({...input,index_grid:[p,q,weak]});
check(changed.channels.length===2 && changed.wide.channels.length===3);
check(changed.comparison.added[0]==='right_TE0' && changed.comparison.changes.length===4);
const tm=guide2ds({...input,polarization:'TM',index_grid:[p,q,p]});
check(tm.reciprocal && tm.wide.reciprocal);
for (const bad of [{padding_cells:0},{padding_cells:20},{phase_floor:0},{min_overlap:2}]) {
  let failed=false;
  try {guide2ds({...input,...bad});} catch {failed=true;}
  check(failed);
}
