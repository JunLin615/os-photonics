'use strict';
const rectphase=require('../os_photonics/rectphase.cjs');
const rectbound=require('../os_photonics/rectbound.cjs');
function check(ok) { if (!ok) throw Error('unexpected open port phase result'); }
function near(a,b,t=1e-8) { if (!(Math.abs(a-b)<t)) throw Error(a+' vs '+b); }
const input={wavelength_nm:1550,n_core:3.48,n_clad:1.44,core_nm:[500,220],
  length_nm:2000,incident_sqrt_W:[[1,0],[0,1]]};
const r=rectphase(input);

check(r.status==='tracked' && r.beat_length_nm>2000);
near(r.plus_W,1+Math.sin(r.phase_difference_rad));
near(r.minus_W,1-Math.sin(r.phase_difference_rad));
near(r.input_W,2);
near(r.balance_error_W,0);
near(r.phase_difference_rad,2*Math.PI*input.length_nm/r.beat_length_nm);
for (const q of [r.Ex,r.Ey]) {
  check(q.fineStep.overlap>0.999 && Math.abs(q.step_delta)<0.0001);
  check(Math.abs(q.mode.energy_mismatch)<1e-8);
  near(q.mode.energy_J_m*input.length_nm*1e6,q.mode.energy_group_index*input.length_nm*1e6/299792458);
}
// Good step convergence alone does not certify a finite basis.
check(Math.abs(r.basis.delta_phase_rad)>0.5);
check(Math.abs(r.energy_differential_delay_fs-r.differential_delay_fs)>0.1);
check(Math.abs(r.scale.delta_energy_delay_fs)>1);

// Exchange axes in the same physical guide. Parity labels exchange and
// reverse signed delays, even when propagation order changes.
const swap=rectphase({...input,core_nm:[220,500]});
near(swap.phase_difference_rad,-r.phase_difference_rad);
near(swap.plus_W,r.minus_W);
near(swap.differential_delay_fs,-r.differential_delay_fs,1e-6);

// A square must preserve any coherent polarization. Do not invent a
// finite beat length for a rotational degeneracy.
const square=rectphase({...input,degree:6,core_nm:[400,400],incident_sqrt_W:[[1,0],[1,0]]});
near(square.phase_difference_rad,0);
near(square.differential_delay_fs,0,1e-6);
near(square.plus_W,2);
near(square.minus_W,0);
check(square.beat_length_nm===null);
const empty=rectphase({...input,n_core:1.44});
check(empty.status==='no_resolved_pair' && empty.output_sqrt_W===undefined);

// Independent wavelength derivative with a fixed physical basis.
const mode=r.Ex.mode;
const beta=f=>rectbound({...input,polarization:'Ex',scale_nm:mode.scale_nm,
  wavelength_nm:input.wavelength_nm*f}).fine.n_eff;
const ng=mode.n_eff-(beta(1.0005)-beta(0.9995))/0.001;
near(ng,r.Ex.group_index,0.0001);
