'use strict';
const fdfdmode=require('../os_photonics/fdfdmode.cjs');
const aslab=require('../os_photonics/aslab.cjs');
function check(x) { if (!x) throw Error('unexpected FDFD mode result'); }
function near(x,y,tol=1e-11) { if (!(Math.abs(x-y)<tol)) throw Error(x+' vs '+y); }
const input={wavelength_nm:1550,polarization:'TM',spacing_nm:10,count:2,padding_cells:50,
  index_profile:[...Array(100).fill(1.45),...Array(22).fill(3.48),...Array(100).fill(1)]};
const r=fdfdmode(input);

check(r.box_count===1 && r.modes[0].window_delta_n_eff>2e-5);
const profile=(bottom,core,top)=>[...Array(bottom).fill(1.45),...Array(core).fill(3.48),...Array(top).fill(1)];
for (const polarization of ['TE','TM']) {
  const te=polarization==='TE';
  const request={...input,polarization,index_profile:profile(200,22,200)};
  const a=fdfdmode(request), m=a.modes[0], fine=a.mesh.modes[0];
  const ref=aslab({wavelength_nm:1550,n_bottom:1.45,n_core:3.48,n_top:1,
    thickness_nm:220,polarization,x_nm:a.face_x_nm}).modes[0];
  check(Math.abs(fine.n_eff-ref.n_eff)<Math.abs(m.n_eff-ref.n_eff)/3.8);
  near(fine.n_eff,ref.n_eff,0.00053);
  check(m.residual_n2<1e-9);
  near(m.power_W_m,1);
  near(a.face_x_nm[199],-110);
  const axial=te?'Hz_A_m':'Ez_V_m';
  for (const i of [199,221]) near(m.fields[axial][i][1]/ref.fields[axial][i][1],1,0.003);
  // Cellwise transverse flux balance reconstructed from longitudinal
  // fields, checked at every interior cell including both interfaces.
  const Z=376.730313668, k=2*Math.PI/1550;
  const primary=m.fields[te?'E_V_m':'H_A_m'].map(v=>v[0]);
  const flux=m.fields[axial].map(v=>v[1]*k*(te ? -Z : 1/Z));
  const peak=Math.max(...primary.map(Math.abs));
  for (let i=1;i<primary.length-1;++i) {
    const eps=request.index_profile[i]**2;
    const d=(flux[i]-flux[i-1])/10;
    near((d+k*k*(eps-m.n_eff**2)*primary[i]*(te?1:1/eps))/(k*k*peak),0,1e-10);
  }
  const mirrored=fdfdmode({...request,index_profile:request.index_profile.slice().reverse()});
  near(mirrored.modes[0].n_eff,m.n_eff);
  near(mirrored.modes[0].fields[axial][221][1],-m.fields[axial][199][1],1e-6);
}

const two=fdfdmode({...input,count:4,index_profile:profile(120,70,120)});
check(two.modes.length>=2);
const [a,b]=two.modes;
near(a.fields.E_V_m.reduce((v,[e],i)=>v+e*b.fields.H_A_m[i][0]*5e-9,0),0);
const flat=fdfdmode({...input,index_profile:Array(60).fill(1.45)});
check(flat.modes.length===0 && flat.box_count===0);
const stack=fdfdmode({...input,index_profile:[...profile(100,18,8),...profile(8,24,100)]});
check(stack.modes.length===2 && stack.modes[0].n_eff>stack.modes[1].n_eff);
for (const bad of [{spacing_nm:0},{count:0},{index_profile:[1,0,1]},
    {polarization:'s'},{padding_cells:-1}]) {
  let failed=false;
  try {fdfdmode({...input,...bad});} catch {failed=true;}
  check(failed);
}
