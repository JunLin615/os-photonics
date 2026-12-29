'use strict'
const solve=require('../os_photonics/conical.cjs')
const q={"wavelength_nm":600,"period_nm":900,"angle_deg":25,"azimuth_deg":55,"thickness_nm":140,"fill":0.5,"ridge_n":[1.5,0.03],"groove_n":1,"harmonics":4,"nearfield":{"source":"synthetic","incident_W_m2":100000000,"jones":[0.7071067811865476,[0,0.7071067811865476]],"probes":[{"x_nm":10}],"volume":{"shape":[16,8],"center_m":[0,0,0],"length_y_m":0.00001,"loss_atol":0.0001}}}
const check=ok=>{if(!ok)throw Error('Conical mapping mismatch')}
const base=solve(q).nearfield.volume
const moved=solve({...q,shift_nm:450}).nearfield.volume
check(base.status==='mapped' && moved.status==='mapped')
check(Math.abs(base.mapping_error_W)<1e-17&&Math.abs(base.total_W/3.47464e-5-1)<1e-6)
base.power_W.forEach((p,i)=>check(Math.abs(p-moved.power_W[i+(i%16<8?8:-8)])<1e-17))
q.nearfield.volume.loss_atol=0
const fail=solve(q).nearfield.volume
check(fail.status==='flux_unresolved'&&fail.grid===null&&fail.power_W===null)
q.nearfield.volume.loss_atol=.001
q.nearfield.volume.shape=[11,7]
const {thickness_nm,fill,ridge_n,groove_n,...device}=q
const profile={ridge_n,groove_n,fill:.31,thickness_nm:51}
const multi=solve({...device,layers:[profile,{...profile,shift_nm:-632,thickness_nm:74}]}).nearfield.volume
check(multi.layer_W.length===2&&multi.grid.generation_W_m3.length===77&&Math.abs(multi.mapping_error_W)<1e-16)
