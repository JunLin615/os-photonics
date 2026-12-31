'use strict'
const assert=require('node:assert/strict')
const patch=require('../os_photonics/array_patch.cjs')
const sample=require('../os_photonics/examples.cjs').array_patch
const close=(a,b,t=1e-12)=>assert(Math.abs(a-b)<=t, [a,b])
const base=patch(sample)
assert.equal(base.status,'computed')
assert.equal(base.cubes,9)
assert.equal(base.finite.tiles.length,9)
close(base.footprint_W,405**2*1e-18*1000*Math.cos(Math.PI/12),1e-26)
close(base.finite.absorption_W,base.finite.tiles.reduce((s,t)=>s+t.absorption_W,0),1e-26)
close(base.finite.mean_interior_W,base.finite.tiles[4].absorption_W,1e-26)
close(base.finite.balance_error_W,0,1e-23)
const vacuum=patch({...sample,indices:[[1]]})
assert.equal(vacuum.finite.absorption_W,0)
assert.equal(vacuum.finite_model,null)
close(vacuum.periodic.T,1,1e-8)
const n=[1.4,.04]
const spec={...sample,angle_deg:0,azimuth_deg:0,periods:[1,1],indices:[[n]]}
const one=patch(spec)
const direct=require('../os_photonics/cubewave.cjs')({wavelength_nm:532,pitch_nm:45,
  cells:[{ijk:[0,0,0],n}],origin_nm:[0,0,22.5]})
close(one.finite.absorption_nm2,direct.absorption_nm2,1e-10)
assert.equal(one.finite.mean_interior_W,null)
const film=require('../os_photonics/film.cjs')({wavelength_nm:532,angle_deg:0,
  polarization:'s',layers:[{n,thickness_nm:45}],substrate_n:1})
close(one.periodic.A,film.A,1e-8)
const refined=patch({...spec,subdivision:2})
assert.equal(refined.cubes,8)
close(refined.periodic.A,one.periodic.A)
assert.equal(refined.finite_model.pitch_nm,22.5)
const tooLarge=patch({...sample,periods:[8,9]})
assert.equal(tooLarge.status,'over_budget')
assert(!tooLarge.finite)
assert.throws(()=>patch({...sample,jones:[[1,0],[1,0]]}))
assert.throws(()=>patch({...sample,substrate_n:1.5}))
const circ=patch({...sample,jones:[[Math.SQRT1_2,0],[0,Math.SQRT1_2]]})
const loss=require('../os_photonics/crossed.cjs')(circ.periodic_model).loss
close(circ.periodic.A,(loss[0][0][0]+loss[1][1][0])/2-loss[0][1][1])
assert.equal(patch({...sample,rtol:1e-14}).status,'unresolved')
const grating=patch({...spec,pixel_nm:70,indices:[[1,1,1,1,n,1,1,1,1]]})
assert.equal(grating.periodic.orders.length,6)
assert(grating.periodic.orders.filter(o=>o.m!==0).every(o=>o.fraction>0))
assert.equal(patch({...spec,pixel_nm:200}).status,'unsupported')

// A gap contributes phase and depth but no finite material cells.
const {indices,...bare}=spec
const stack={...bare,periods:[2,1],layers:[
  {indices:[[n]]},{indices:[[1]],depth_pixels:2},{indices:[[[1.9,.1]]]}]}
const pair=patch(stack)
const reference=require('../os_photonics/film.cjs')({wavelength_nm:532,angle_deg:0,
  polarization:'p',layers:[{n,thickness_nm:45},{n:1,thickness_nm:90},
    {n:[1.9,.1],thickness_nm:45}],substrate_n:1})
close(pair.periodic.A,reference.A,1e-8)
assert.equal(pair.back_nm,180)
assert.equal(pair.cubes,4)
const cut=patch({...stack,missing:[[0,0],[1,0,0]]})
assert.equal(cut.status,'computed')
close(cut.periodic.absorption_W,pair.periodic.absorption_W,1e-26)
assert.equal(cut.cubes,1)
assert.deepEqual(cut.finite.tiles[0].missing_layers,[0,1,2])
assert.deepEqual(cut.finite.tiles[1].missing_layers,[0])
assert.deepEqual(cut.finite.sites[0].center_nm,[22.5,0,157.5])
assert.deepEqual(cut.finite.sites[0].ijk,cut.finite_model.cells[0].ijk)
assert.deepEqual(cut.finite.layer_W,[0,0,cut.finite.absorption_W])
assert.deepEqual(cut.finite.tiles[1].layer_W,cut.finite.layer_W)
close(pair.finite.layer_W.reduce((a,b)=>a+b),pair.finite.absorption_W,1e-26)
assert.equal(patch({...stack,missing:[[0,0],[1,0]]}).finite.absorption_W,0)
const mapped=patch({...bare,layers:[{indices:[[1,n],[1,1]]}],subdivision:2})
assert(mapped.finite.sites.every(s=>s.pixel.join()==='1,0' && s.center_nm[0]>0 && s.center_nm[1]<0))
for (const missing of [[[2,0]],[[1,0,3]],[[0,0,0],[0,0]],[[1,.2]]])
  assert.throws(()=>patch({...stack,missing}))
assert.throws(()=>patch({...stack,indices}))
assert.throws(()=>patch({...stack,layers:[{indices},{indices:[[1,1]]}]}))

// A grazing periodic order has no bearing on an isolated device.
const cutoff={...spec,pixel_nm:133,indices:[[n,1,1,1]]}
assert.throws(()=>patch(cutoff),/grazing|cutoff/i)
const standalone=patch({...cutoff,operation:'finite'})
assert.equal(standalone.status,'computed')
assert(!('periodic' in standalone || 'finite_minus_periodic_W' in standalone))
const device=patch({...cutoff,operation:'build'})
assert.equal(device.status,'built')
assert.deepEqual(device.finite_model,standalone.finite_model)
assert.deepEqual(device.owners,[{tile:0,layer:0,pixel:[0,0]}])
const field=require('../os_photonics/nearfield.cjs')({device:device.voxel_model,
  points_nm:[[0,0,500]]})
assert.equal(field.samples.length,1)
const offAxis={...sample,background_n:1.33,indices:[[1.5]],angle_deg:-31,azimuth_deg:425,
  jones:[[Math.SQRT1_2,0],[0,Math.SQRT1_2]]}
const combined=patch(offAxis),isolated=patch({...offAxis,operation:'finite'})
close(combined.finite.absorption_W,isolated.finite.absorption_W,1e-25)
close(combined.finite.scattering_W,isolated.finite.scattering_W,1e-25)
for (const key of ['p_axis','s_axis','direction'])
  combined.incident[key].forEach((v,i)=>close(v,isolated.incident[key][i]))
for (const bad of [{indices:[[[1,-.01]]]},{indices:[[1],[2,3]]},{angle_deg:90}])
  assert.throws(()=>patch({...cutoff,...bad,operation:'build'}))

const detector={axis:[0,0,1],x_axis:[1,0,0],size_m:[.0001,.0001],distance_m:.1,nodes:4}
const materials={glass:{source:'synthetic',samples:[[500,1.3,0],[564,1.5,.08]]},air:1}
const scan={...spec,materials,indices:[['glass']],background_n:'air',
  receivers:[detector,{...detector,reference_W:1e-12,axis:[0,0,-1]}]}
const read=patch(scan)
close(read.indices_at_wavelength.glass[0],1.4)
close(read.indices_at_wavelength.glass[1],.04)
close(read.finite.absorption_W,one.finite.absorption_W,1e-25)
read.receivers.forEach((r,i)=>{
  assert.equal(r.status,'computed')
  assert.deepEqual(r,require('../os_photonics/cubereceiver.cjs')({...scan.receivers[i],
    device:read.finite_model,irradiance_W_m2:scan.irradiance_W_m2}))
})
const empty=patch({...scan,missing:[[0,0]]})
assert.equal(empty.receivers[0].mode_W,0)
close(empty.receivers[1].plus_W,5e-13,1e-25)
assert.equal(patch({...scan,rtol:1e-14}).receivers[0].status,'source_unresolved')
assert.throws(()=>patch({...scan,background_n:'glass'}),/transparent/)
assert.throws(()=>patch({...scan,wavelength_nm:565}),/outside/)
assert.throws(()=>patch({...scan,indices:[['toString']]}),/Unknown material/)
assert.throws(()=>patch({...scan,receivers:[{...detector,irradiance_W_m2:2}]}))

// The larger point-dipole grid is an explicit model choice.
const wide={...spec,pixel_nm:15,periods:[10,8],missing:[[3,2]]}
assert.equal(patch(wide).status,'over_budget')
const pairs=patch({...wide,iterative:{}})
const fft=patch({...wide,iterative:{interaction:'fft',fields:true}})
assert.equal(fft.status,'computed')
assert.equal(fft.finite.status,'converged')
assert.equal(fft.finite_model.task,'voxeliter')
assert.equal(fft.finite.sites.length,79)
assert.equal(fft.finite.tiles[23].absorption_W,0)
assert(fft.finite.far_field.length>0)
close(fft.finite.absorption_W,pairs.finite.absorption_W,1e-24)
const budget=patch({...wide,iterative:{max_cells:64}})
assert.equal(budget.status,'over_budget')
assert.deepEqual(budget.periodic,fft.periodic)
const failed=patch({...wide,iterative:{max_iterations:0}})
assert.equal(failed.status,'unresolved')
assert.equal(failed.finite_diagnostics.status,'iteration_limit')
assert.equal(failed.finite,undefined)
const small=patch({...spec,iterative:{},operation:'build'})
const directPoint=require('../os_photonics/voxel.cjs')(small.voxel_model)
close(patch({...spec,iterative:{}}).finite.absorption_nm2,directPoint.absorption_nm2,1e-9)
assert.throws(()=>patch({...scan,iterative:{}}))
assert.throws(()=>patch({...wide,iterative:{cells:[]}}))

// Global shifts move both models. A local repair affects only the patch.
const stacked={...bare,periods:[2,1],layers:[{indices:[[n,1]],shift_pixels:[1,0]}]}
const moved=patch(stacked)
const cyclic=patch({...bare,periods:[2,1],indices:[[1,n]]})
close(moved.periodic.A,cyclic.periodic.A)
assert.deepEqual(moved.finite.sites.map(s=>s.center_nm),cyclic.finite.sites.map(s=>s.center_nm))
assert.equal(moved.periodic_model.layers[0].shift_x_nm,45)
const repair=patch({...stacked,materials,overrides:[
  {at:[0,0,0],indices:[['glass','air']],shift_pixels:[-1,1]},
  {at:[1,0,0],indices:[[1,1]]}]})
assert.equal(repair.cubes,1)
assert.deepEqual(repair.finite.sites[0].center_nm,[-67.5,45,22.5])
assert.deepEqual(repair.periodic,moved.periodic)
close(repair.finite.absorption_W,one.finite.absorption_W,1e-26)
const half=patch({...stacked,subdivision:2,overrides:[{at:[0,0,0],shift_pixels:[.5,0]}]})
assert.equal(half.finite.sites[0].center_nm[0],-11.25)
assert.throws(()=>patch({...stacked,overrides:[{at:[0,0,0],shift_pixels:[2,0]}]}),/overlap/)
assert.throws(()=>patch({...stacked,overrides:[{at:[0,0,0],shift_pixels:[.5,0]}]}),/align/)
assert.throws(()=>patch({...stacked,missing:[[0,0]],overrides:[{at:[0,0,0],indices:[[1,1]]}]}))

// Transparent half space. For an index-matched support the transformed
// moments, including complex phase, must agree with free-space dipoles.
const suspended={...sample,pixel_nm:20,periods:[2,1],angle_deg:-20,azimuth_deg:36,
  jones:[[.8,0],[0,.6]],indices:[[n,1],[1,1]],depth_pixels:2}
const space=patch({...suspended,iterative:{}})
const matched=patch({...suspended,support:{n:1,gap_nm:60}})
close(matched.periodic.A,space.periodic.A,1e-8)
assert.equal(matched.status,'computed')
close(matched.finite.absorption_W,space.finite.absorption_W,1e-24)
const freeMoments=require('../os_photonics/voxeliter.cjs')(space.finite_model).moments
const glassMoments=require('../os_photonics/subvoxel.cjs')(matched.finite_model).moments
glassMoments.forEach(({moment_nm3},i)=>{
  assert.deepEqual(matched.finite.sites[i].center_nm,space.finite.sites[i].center_nm)
  moment_nm3.forEach((z,j)=>z.forEach((v,k)=>close(v,(j?-1:1)*freeMoments[i].moment_nm3[j][k],1e-8)))
})
const supported=patch({...spec,support:{n:1.5,gap_nm:60,collection:{na:1.4}}})
const gapFilm=require('../os_photonics/film.cjs')({wavelength_nm:532,angle_deg:0,
  polarization:'p',layers:[{n,thickness_nm:45},{n:1,thickness_nm:60}],substrate_n:1.5})
close(supported.periodic.A,gapFilm.A,1e-8)
assert.equal(supported.status,'computed')
assert.equal(supported.finite.collection.status,'computed')
assert(supported.finite.supercritical_nm2>0)
close(supported.finite.work_W,supported.finite.scattering_W+supported.finite.absorption_W,1e-18)
assert.equal(supported.interface_z_nm,105)
assert.equal(supported.finite_model.origin_nm[2],82.5)
const contact=patch({...spec,support:{n:1.5,gap_nm:0}})
const filmOnGlass=require('../os_photonics/film.cjs')({wavelength_nm:532,angle_deg:0,
  polarization:'p',layers:[{n,thickness_nm:45}],substrate_n:1.5})
assert.equal(contact.status,'computed')
assert.equal(contact.periodic_model.layers.length,1)
close(contact.periodic.A,filmOnGlass.A,1e-8)
const limit=patch({...spec,support:{n:1.5,gap_nm:1e-7}})
for(const key of ['absorption_nm2','scattering_nm2','supercritical_nm2'])
  close(contact.finite[key],limit.finite[key],1e-8*limit.finite[key])
const flush=patch({...suspended,pixel_nm:20.3,support:{n:1,gap_nm:0}})
close(flush.finite.absorption_W,patch({...suspended,pixel_nm:20.3,iterative:{}}).finite.absorption_W,1e-24)
assert.equal(flush.finite_model.origin_nm[2],10.15)
assert.deepEqual(flush.finite_model.cells.map(c=>c.ijk[2]),[1,0,1,0])
assert.throws(()=>patch({...spec,support:{n:1.5,gap_nm:-1}}))
assert.throws(()=>require('../os_photonics/subvoxel.cjs')({...contact.finite_model,origin_nm:[0,0,22.49]}))
assert.throws(()=>patch({...spec,support:{n:1.5,gap_nm:2},iterative:{}}))

// The same physical rectangle clips the order directions. Specular
// power is kept separate even when the finite structure is empty.
const ports=read.periodic.apertures
close(ports[0].collected_W,read.footprint_W*read.periodic.T,1e-26)
close(ports[1].specular_W,read.footprint_W*read.periodic.R,1e-26)
assert.equal(ports[1].diffracted_W,0)
assert.equal(ports[0].hits.find(h=>h.side==='R').xy_m,null)
const plane=patch({...scan,indices:[[1]]})
close(plane.periodic.apertures[0].specular_W,plane.footprint_W,1e-22)
assert.equal(plane.receivers[0].collected_W,0)
const firstAngle=Math.asin(532/630)
const firstOrder={...detector,axis:[Math.sin(firstAngle),0,Math.cos(firstAngle)],
  x_axis:[Math.cos(firstAngle),0,-Math.sin(firstAngle)]}
const clipped=patch({...spec,pixel_nm:70,indices:[[1,1,1,1,n,1,1,1,1]],
  receivers:[detector,firstOrder]})
const off=clipped.periodic.apertures[1]
assert.equal(off.specular_W,0)
const accepted=off.hits.filter(h=>h.accepted)
assert.equal(accepted.length,1)
assert.equal(accepted[0].m,1)
assert.equal(accepted[0].side,'T')
close(accepted[0].xy_m[0],0,1e-14)
assert(off.diffracted_W>0)

// Shared glass-side annular sector, with azimuth in the substrate frame.
{
  const setup={...spec,pixel_nm:30,angle_deg:30,azimuth_deg:40}
  const aperture=(collection,extra={})=>patch({...setup,...extra,support:{n:1.5,gap_nm:0,collection}})
  const sector={na:1.3,span_deg:50,azimuth_deg:-40}
  const t=aperture(sector), r=aperture({...sector,side:'upper',na:.9})
  close(t.periodic.collection.specular_W,t.periodic.T*t.footprint_W,1e-25)
  close(r.periodic.collection.specular_W,r.periodic.R*r.footprint_W,1e-25)
  close(t.periodic.collection.hits[0].radial_na,.5)
  close(t.periodic.collection.hits[0].azimuth_deg,-40)
  assert.equal(aperture({...sector,azimuth_deg:40}).periodic.collection.collected_W,0)
  assert.equal(aperture({...sector,inner_na:.6}).periodic.collection.collected_W,0)
  const p=aperture({...sector,analyzer:[1,0,0]})
  // Include the small solver cross-polarized amplitude. The ideal
  // zero-conversion reference is tracked independently in #1990.
  const [P,S]=p.periodic.orders.find(o=>o.side==='T').amplitude
  const phi=40*Math.PI/180
  const xx=P.reduce((sum,v,i)=>sum+(v*Math.cos(phi)-S[i]*Math.sin(phi))**2,0)
  close(p.periodic.collection.selected_W,p.footprint_W*xx,1e-25)
  const h=Math.SQRT1_2
  const circular=aperture({...sector,analyzer:[0,0,-1]},
    {indices:[[1]],angle_deg:0,azimuth_deg:0,jones:[[h,0],[0,h]]})
  close(circular.periodic.collection.selected_W,circular.periodic.T*circular.footprint_W,1e-25)
  const high=aperture({na:1.5,inner_na:1.1},
    {pixel_nm:45,indices:[[1,1,1,1,n,1,1,1,1]],angle_deg:0,azimuth_deg:0})
  assert(high.periodic.collection.supercritical_W>0)
  close(high.periodic.collection.supercritical_W,high.periodic.collection.diffracted_W,1e-25)
}

// One shared field and feedback solve, with receivers on both sides.
{
  const receive={source:'synthetic',irradiance_W_m2:spec.irradiance_W_m2,
    reference_sqrt_W:[1e-8,0],phase_rad:[0,1]}
  const collections=[{side:'upper',na:1},{na:1},{inner_na:1,na:1.5,analyzer:[0,1,0],receive}]
  const support={n:1.5,gap_nm:60,collections}
  const bank=patch({...spec,support})
  let sum=0
  collections.forEach((collection,i)=>{
    const single=patch({...spec,support:{n:1.5,gap_nm:60,collection}})
    assert.deepEqual(bank.finite.collections[i],single.finite.collection)
    assert.deepEqual(bank.periodic.collections[i],single.periodic.collection)
    assert.equal(bank.finite.collections[i].status,'computed')
    sum+=bank.finite.collections[i].collected_nm2
  })
  close(sum,bank.finite.scattering_nm2,1e-9)
  assert.throws(()=>patch({...spec,support:{...support,collection:collections[0]}}))
  assert.throws(()=>patch({...spec,support:{...support,collections:[]}}))
  assert.throws(()=>patch({...spec,support:{...support,collections:[{...collections[2],
    receive:{...receive,irradiance_W_m2:2}}]}}))
}

// Focus through glass. Use subvoxel x',y' axes directly, without the
// free-space incident phase of the plane-wave comparison.
{
  const glass_pupil={source:'synthetic',power_W:.001,na:1.4,inner_na:.8,origin_xy_nm:[9,15]}
  const receive={source:'synthetic',reference_sqrt_W:[1e-4,0],phase_rad:[0,1]}
  const collection={na:1.4,inner_na:.8,analyzer:[1,0,0],receive}
  const support={n:1.5,gap_nm:0,feedback_rtol:1e-11,glass_pupil,polarization:'y',collection}
  const device={task:'array_patch',source:'synthetic',wavelength_nm:532,periods:[2,1],
    indices:[[[1.4,.04]]],pixel_nm:30,operation:'finite',support,export_models:true}
  const r=patch(device)
  assert.equal(r.status,'computed')
  assert(!('periodic_model' in r || 'footprint_W' in r || 'cell_W' in r))
  const direct=require('../os_photonics/subvoxel.cjs')({wavelength_nm:532,substrate_n:1.5,
    glass_pupil,collection,polarization:'y',feedback_rtol:1e-11,pitch_nm:30,
    origin_nm:[-15,0,15],cells:[0,1].map(x=>({ijk:[x,0,0],n:[1.4,.04]}))})
  assert.deepEqual(r.finite.beam,direct.beam)
  close(r.finite.absorption_W,direct.heat.power_W,1e-20)
  const heat=require('../os_photonics/voxelheat.cjs')({device,source:'synthetic',
    origin_m:[0,0,0],axes_bench:[[1,0,0],[0,1,0],[0,0,1]],sheet_z_m:30e-9})
  assert.equal(heat.status,'projected')
  close(heat.heat.total_W,direct.beam.absorbed_W,1e-20)
  for (const extra of [{angle_deg:0},{operation:'compare'},{irradiance_W_m2:1},{missing:[[0,0],[1,0]]}])
    assert.throws(()=>patch({...device,...extra}))
}
