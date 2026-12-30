'use strict'
const crossed = require('./crossed.cjs')
const cubewave = require('./cubewave.cjs')
const positive = v => Number.isFinite(v) && v>0
const check = (ok,msg) => { if (!ok) throw new RangeError(msg) }
const abs2 = ([x,y]) => x*x+y*y
const mul = ([x,y],[u,v]) => [x*u-y*v,x*v+y*u]
const add = ([x,y],[u,v]) => [x+u,y+v]

module.exports = function patch({
  task, source, wavelength_nm, pixel_nm, indices, depth_pixels=1, periods,
  background_n=1, angle_deg=0, azimuth_deg=0, jones=[[1,0],[0,0]],
  irradiance_W_m2, harmonics=1, subdivision=1, nodes=5, polar_nodes=8, rtol=1e-5,
  export_models=false, ...unknown
}) {
  check(!Object.keys(unknown).length,'Unknown patch option: '+Object.keys(unknown).join(', '))
  check(typeof source==='string' && source.trim() && typeof export_models==='boolean',
    'Provide a source and optional boolean export_models')
  check([wavelength_nm,pixel_nm,background_n,irradiance_W_m2].every(positive),
    'Expected positive wavelength, pitch, index and irradiance')
  check(Array.isArray(periods) && periods.length===2 &&
    [...periods,depth_pixels,subdivision].every(n=>Number.isSafeInteger(n) && n>0),
    'Expected positive integer periods [x,y], depth_pixels and subdivision')
  check(Array.isArray(jones) && jones.length===2 && jones.every(z=>
    Array.isArray(z) && z.length===2 && z.every(Number.isFinite)) &&
    Math.abs(abs2(jones[0])+abs2(jones[1])-1)<=1e-12,'Expected normalized complex [p,s]')
  const [nx,ny]=periods
  const sx=indices?.[0]?.length, sy=indices?.length
  const period_nm=sx*pixel_nm, period_y_nm=sy*pixel_nm
  const unit={task:'crossed',wavelength_nm,indices,period_nm,period_y_nm,harmonics,
    thickness_nm:depth_pixels*pixel_nm,angle_deg,azimuth_deg,
    incident_n:background_n,substrate_n:background_n}
  const periodic=crossed(unit)
  const {direction,p_axis,s_axis}=periodic.incident
  const polarization=p_axis.map((p,i)=>add(mul([p,0],jones[0]),mul([s_axis[i],0],jones[1])))
  const orders=periodic.orders.map(o=>{
    const amplitude=o.jones.map(([a,b])=>add(mul(a,jones[0]),mul(b,jones[1])))
    const fraction=abs2(amplitude[0])+abs2(amplitude[1])
    return {...o,amplitude,fraction}
  })
  const total=side=>orders.reduce((v,o)=>v+(o.side===side ? o.fraction : 0),0)
  const R=total('R'),T=total('T'),A=1-R-T
  const cell_W=period_nm*period_y_nm*direction[2]*irradiance_W_m2*1e-18
  const count=nx*ny
  check(Number.isSafeInteger(count) && positive(cell_W*count),'Out of range projected footprint')
  const active=[]
  indices.forEach((row,y)=>row.forEach((n,x)=>{
    const [real,imag]=Array.isArray(n)?n:[n,0]
    if (real!==background_n || imag!==0) active.push({x,y,n})
  }))
  const pitch_nm=pixel_nm/subdivision
  const cubes=active.length*depth_pixels*count*subdivision**3
  check(Number.isSafeInteger(cubes),'Cube count out of range')
  const result={source,period_nm,period_y_nm,front_nm:0,back_nm:unit.thickness_nm,
    cell_W,footprint_W:cell_W*count,cubes,pitch_nm,incident:periodic.incident,
    periodic:{R,T,A,orders,harmonics,minimum_loss:periodic.minimum_loss,
      absorption_W:A*cell_W*count,warnings:periodic.warnings},
    warnings:['harmonic_refinement_required','cube_refinement_required','finite_cross_sections_only']}
  if (export_models) result.periodic_model=unit
  const fail=reason=>({...result,status:'over_budget',reason})
  if (cubes>64 || count>64) return fail('Reduce patch size or subdivision to 64 occupied cubes and 64 tiles')
  const kd=2*Math.PI*background_n/wavelength_nm*pitch_nm
  if (cubes && (kd<1e-4 || kd>2)) return {...result,status:"unsupported",reason:"Require .0001 ≤ host kd ≤ 2"}
  const cells=[],owners=[]
  for (let j=0;j<ny;j++) for (let i=0;i<nx;i++) {
    for (const {x,y,n} of active) {
      for (let u=0;u<subdivision;u++) for (let v=0;v<subdivision;v++) {
        for (let k=0;k<depth_pixels*subdivision;k++) {
          cells.push({ijk:[(i*sx+x)*subdivision+u,(j*sy+y)*subdivision+v,k],n})
          owners.push(j*nx+i)
        }
      }
    }
  }
  for (let axis=0;axis<3;axis++) {
    const pos=cells.map(c=>c.ijk[axis])
    if (Math.max(...pos)-Math.min(...pos)>256) return fail('Cube span exceeds 256 pitches')
  }
  const origin_nm=[(pitch_nm-nx*period_nm)/2,(pitch_nm-ny*period_y_nm)/2,pitch_nm/2]
  const finite={task:'cubewave',wavelength_nm,background_n,pitch_nm,cells,origin_nm,
    direction,polarization,nodes,polar_nodes,rtol}
  if (export_models) result.finite_model=cubes?finite:null
  const solved=cubes ? cubewave(finite) : {status:'computed',moments:[],scattering_nm2:0,
    extinction_nm2:0,absorption_nm2:0,balance_error_nm2:0,diagnostics:{empty:true}}
  if (solved.status==='over_budget') return fail('Too many distinct cube displacements')
  const scale=irradiance_W_m2*1e-18
  const tiles=Array.from({length:count},(_,k)=>{
    const x=k%nx, y=Math.floor(k/nx)
    return {x,y,edge:x===0||y===0||x===nx-1||y===ny-1,absorption_W:0}
  })
  solved.moments.forEach((site,i)=>{tiles[owners[i]].absorption_W+=scale*site.absorption_nm2})
  const mean=edge=>{
    const list=tiles.filter(t=>t.edge===edge)
    return list.length?list.reduce((v,t)=>v+t.absorption_W,0)/list.length:null
  }
  const {moments,...summary}=solved
  const absorption_W=scale*solved.absorption_nm2
  return {...result,status:solved.status,finite:{...summary,absorption_W,tiles,
    mean_edge_W:mean(true),mean_interior_W:mean(false),scattering_W:scale*solved.scattering_nm2,
    extinction_W:scale*solved.extinction_nm2,balance_error_W:scale*solved.balance_error_nm2},
    finite_minus_periodic_W:absorption_W-result.periodic.absorption_W}
}
