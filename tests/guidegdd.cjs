'use strict';
const guidegdd=require('../os_photonics/guidegdd.cjs');
function check(v) { if (!v) throw Error('unexpected dispersive port result'); }
function near(x,y,t=1e-7) { if (!(Math.abs(x-y)<t)) throw Error(x+' vs '+y); }
const p=[1,1,1,2,2,1,1,1];
const input={wavelengths_nm:[1000],polarization:'TE',spacing_nm:100,dz_nm:50,
  index_grid:[p,p,p,p],from:'left_TE0',to:'right_TE0'};
const r=guidegdd(input).centers[0];

check(r.comparison.status==='compared' && r.base.status==='estimated');
check(Math.abs(r.comparison.gdd_delta_fs2)>0.04);

// Uniform transverse sine in a material linear in vacuum wavelength.
// k*n*d = D omega + constant, so differentiate the exact discrete
// longitudinal dispersion twice, including the material slope.
const material={source:'synthetic linear n',samples:[[900,1.48,0],[1100,1.52,0]]};
const row=Array(8).fill(material);
const spec={...input,index_grid:Array(8).fill(row),trim_steps:[1,2]};
const D=1.3*50/299.792458, kd=2*Math.PI*1.5*50/1000;
const theta=Math.acos(1-0.5*(kd*kd-Math.sin(Math.PI/16)**2));
const slope=kd*D/Math.sin(theta);
const curvature=(D*D-Math.cos(theta)*slope*slope)/Math.sin(theta);
for (const polarization of ['TE','TM']) {
  const result=guidegdd({...spec,polarization,from:'left_'+polarization+'0',to:'right_'+polarization+'0'});
  const a=result.centers[0].base;
  near(a.gd_fs,4*slope);
  near(a.gdd_fs2,4*curvature);
  near(result.reference_planes_nm[0],50);
  near(result.reference_planes_nm[1],250);
}
const stripped=guidegdd({...input,trim_steps:[1,2]}).centers[0].base;
near(stripped.gd_fs,0);
near(stripped.gdd_fs2,0);
const extinct=guidegdd({...input,to:'left_TE0'}).centers[0].base;
check(extinct.status==='low_amplitude' && extinct.gd_fs===null);
const absent=guidegdd({...input,to:'left_TE5'}).centers[0].base;
check(absent.status==='missing_channel' && absent.gdd_fs2===null);

// A different propagating order crosses cutoff in the stencil.
const air=Array(8).fill(1);
const cutoff=Math.PI*100/Math.sin(2*Math.PI/16);
const crossed=guidegdd({...input,index_grid:[air,air],wavelengths_nm:[cutoff*1.0003]});
check(crossed.centers[0].base.status==='mode_set_change');
const stepped=guidegdd({...input,phase_limit_rad:1e-5}).centers[0].base;
check(stepped.status==='phase_step');
const q=p.slice();
q[4]=1.9;
for (const bad of [{trim_steps:[1,0],index_grid:[p,q,p]},
    {relative_step:0},{from:'TE0'},{index_grid:[p,p.map(x=>[x,0.1]),p]}]) {
  let failed=false;
  try {guidegdd({...input,...bad});} catch {failed=true;}
  check(failed);
}

const kink={source:'synthetic table',samples:[[900,1.45,0],[1000,1.5,0],[1100,1.49,0]]};
const knot=guidegdd({...input,index_grid:Array(3).fill(Array(8).fill(kink))});
check(knot.centers[0].base.status==='material_kink');
const mismatch=guidegdd({...input,max_check_rad:1e-15}).centers[0].base;
check(mismatch.status==='phase_model_mismatch' && mismatch.gdd_fs2===null);
