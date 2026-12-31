'use strict'
const crossed = require('./crossed.cjs')
const cubewave = require('./cubewave.cjs')
const {indexAt} = require('./materials.cjs')
const receiver = require('./cubereceiver.cjs').fromSolution
const positive = v => Number.isFinite(v) && v>0
const check = (ok,msg) => { if (!ok) throw new RangeError(msg) }
const abs2 = ([x,y]) => x*x+y*y
const mul = ([x,y],[u,v]) => [x*u-y*v,x*v+y*u]
const add = ([x,y],[u,v]) => [x+u,y+v]

// Temperature and slopes refer to the original lattice, before rotation
// into substrate coordinates. Always start from the cold dispersive index.
function thermalSites(field,cells,owners,depth,background,tables,wavelength_nm) {
  const {source,reference_K,valid_K,slopes_per_K,sites}=field
  check(typeof source==='string' && source.trim() && Array.isArray(valid_K) && valid_K.length===2 &&
    valid_K.every(positive) && Number.isFinite(reference_K) && valid_K[0]<=reference_K && reference_K<=valid_K[1] &&
    Array.isArray(slopes_per_K) && slopes_per_K.length===depth &&
    slopes_per_K.every(a=>Array.isArray(a) && a.length===2 && a.every(Number.isFinite)) &&
    Array.isArray(sites) && sites.length===cells.length,
    'Use sourced temperature data, one pair of slopes per layer and a temperature for each occupied site')
  const data=new Map()
  for(const {ijk,temperature_K} of sites) {
    check(Array.isArray(ijk) && ijk.length===3 && ijk.every(Number.isSafeInteger) &&
      Number.isFinite(temperature_K) && valid_K[0]<=temperature_K && temperature_K<=valid_K[1] &&
      !data.has(ijk.join()),'Expected unique temperature within material range')
    data.set(ijk.join(),temperature_K)
  }
  return cells.map((cell,i)=>{
    const temperature_K=data.get(cell.ijk.join())
    const [n,k]=Array.isArray(cell.n)?cell.n:[cell.n,0]
    const [dn,dk]=slopes_per_K[owners[i].layer]
    const dt=temperature_K-reference_K
    let a=n+dn*dt,b=k+dk*dt
    const table=tables.get(cell.n)
    let sample={}
    if (table) {
      check(table.spec.temperature_K===reference_K && dn===0 && dk===0,
        'Temperature material needs the cold reference temperature and zero layer slopes')
      const value=require('./thermalindex.cjs')(table.spec.thermal_index,wavelength_nm,temperature_K)
      ;[a,b]=value.n
      sample={material:table.name,thermal_sample:value.thermal_sample}
    }
    check(positive(a) && Number.isFinite(b) && b>=0 && (a!==background || b!==0),
      'Check site registration and passive, occupied hot indices')
    cell.n=[a,b]
    return {ijk:cell.ijk,temperature_K,n:cell.n,...sample}
  })
}

module.exports = function patch({
  task, source, wavelength_nm, pixel_nm, indices, depth_pixels, layers, periods, missing=[], overrides=[],
  background_n=1, support_field, temperature_field, thermal_tables=false, displacement_field, angle_deg, azimuth_deg, jones,
  irradiance_W_m2, harmonics=1, subdivision=1, nodes, polar_nodes, rtol, iterative, support,
  export_models=false, operation="compare", materials={}, receivers, ...unknown
}) {
  check(!Object.keys(unknown).length,'Unknown patch option: '+Object.keys(unknown).join(', '))
  check(typeof source==='string' && source.trim() && typeof export_models==='boolean',
    'Provide a source and optional boolean export_models')
  check(materials && typeof materials==='object' && !Array.isArray(materials),
    'Expected a dictionary of named materials')
  check(typeof thermal_tables==='boolean' && (!thermal_tables || support?.glass_pupil),'Use thermal_tables only with a focused patch')
  const evaluated=new Map(), tables=new Map()
  function resolve(value) {
    if (typeof value!=='string') return value
    check(value.trim() && Object.hasOwn(materials,value),'Unknown material: '+value)
    if (!evaluated.has(value)) evaluated.set(value,indexAt(materials[value],wavelength_nm))
    const n=evaluated.get(value)
    // Named thermal materials retain their own evaluated pair objects even
    // when their reference indices coincide at this wavelength.
    if (thermal_tables && materials[value]?.model==='temperature') tables.set(n,{name:value,spec:materials[value]})
    return n
  }
  const host=resolve(background_n)
  check(positive(host) || (Array.isArray(host) && host.length===2 && host[1]===0),
    'Expected a transparent background')
  background_n=Array.isArray(host)?host[0]:host
  const supported=support!==undefined
  const focused=support?.glass_pupil!==undefined
  if (support_field!==undefined)
    check(focused && support.support_layers && typeof support_field.source==='string' &&
      support_field.source.trim() && Array.isArray(support_field.layers) &&
      support_field.layers.length===support.support_layers.length,'Provide a sourced focused field per support layer')
  if (focused) {
    check(operation==='finite' && [angle_deg,azimuth_deg,jones,irradiance_W_m2].every(v=>v===undefined),
      'Use finite operation for glass pupil, without plane-wave angles, Jones pair or irradiance')
  }
  if (angle_deg===undefined) angle_deg=0
  if (azimuth_deg===undefined) azimuth_deg=0
  if (jones===undefined) jones=[[1,0],[0,0]]
  if (supported) {
    const keys=['n','gap_nm','max_cells','panels','azimuth_nodes','feedback_steps','feedback_rtol',
      'quadrature_rtol','rtol','max_iterations','restart','collection','collections']
    if (focused) keys.push('glass_pupil','polarization','near_nm','support_layers')
    check(support && typeof support==='object' && Object.keys(support).every(k=>keys.includes(k)) &&
      (support.gap_nm===0 || positive(support.gap_nm)) && [nodes,polar_nodes,rtol,receivers,iterative].every(v=>v===undefined),
      'Use a nonnegative gap_nm and subvoxel settings under support alone')
    const glass=resolve(support.n)
    const n=Array.isArray(glass) && glass.length===2 && glass[1]===0?glass[0]:glass
    check(positive(n) && n>=background_n && n<=4*background_n,
      'Use transparent support n from one to four times the background index')
    if (support.collections!==undefined)
      check(support.collection===undefined && Array.isArray(support.collections) &&
        support.collections.length>0 && support.collections.length<=16 &&
        support.collections.every(c=>c && (!c.receive || c.receive.irradiance_W_m2===irradiance_W_m2)),
        'Provide 1..16 collections with the patch irradiance instead of collection')
    check(!support.collection?.receive || support.collection.receive.irradiance_W_m2===irradiance_W_m2,
      'Use the same irradiance for support collection and patch')
    support={...support,n}
    if (support.support_layers!==undefined) {
      check(Array.isArray(support.support_layers),'Provide support_layers from patch to pupil')
      support.support_layers=support.support_layers.map(({n,n_z,thickness_nm,...extra},i)=>{
        check(!Object.keys(extra).length,'Use n and thickness_nm for support layers')
        const value=resolve(n)
        const cold=Array.isArray(value)&&value[1]===0?value[0]:value
        if (!support_field) return {n:cold,...(n_z===undefined?{}:{n_z}),thickness_nm}
        const {strain_xy,strain_z,p11,p12,dn}=support_field.layers[i]
        check(n_z===undefined && positive(cold) && positive(thickness_nm) &&
          [strain_xy,strain_z,p11,p12,dn].every(Number.isFinite) && positive(cold+dn),
          'Supply isotropic cold glass and finite thermal and strain data')
        const base=1/(cold+dn)**2
        const transverse=base+(p11+p12)*strain_xy+p12*strain_z
        const axial=base+p11*strain_z+2*p12*strain_xy
        return {n:1/Math.sqrt(transverse),n_z:1/Math.sqrt(axial),thickness_nm:thickness_nm*(1+strain_z)}
      })
      require('./focus_stack.cjs')({...support,background_n,substrate_n:n},2*Math.PI*background_n/wavelength_nm,n/background_n)
    }
    if (focused) {
      const prepared=require('./glasspupil.cjs').prepare({...support,substrate_n:n,wavelength_nm})
      irradiance_W_m2=prepared.heat.irradiance_W_m2
    }
  }
  const useDipoles=iterative!==undefined
  let maxCells=64
  if (supported && support.max_cells!==undefined) {
    maxCells=support.max_cells
    check(Number.isInteger(maxCells) && maxCells>=1 && maxCells<=256,'Use support max_cells from 1 to 256')
  }
  if (useDipoles) {
    const keys=['interaction','max_cells','max_iterations','restart','rtol','balance_rtol',
      'pair_cache_bytes','polar_nodes','azimuth_nodes','fields']
    check(iterative && typeof iterative==='object' && !Array.isArray(iterative) &&
      Object.keys(iterative).every(k=>keys.includes(k)) &&
      [nodes,polar_nodes,rtol,receivers].every(v=>v===undefined),
      'Use only voxeliter options under iterative, without cubewave controls or receivers')
    const {interaction='pairs',max_cells=256}=iterative
    check(['pairs','fft'].includes(interaction) && Number.isInteger(max_cells) &&
      max_cells>0 && max_cells<=(interaction==='fft'?8192:1024),'Invalid iterative grid budget')
    maxCells=max_cells
  }
  if (receivers!==undefined) {
    const keys=['axis','x_axis','distance_m','size_m','reference_W','analyzer',
      'reference_phase_rad','reference_phase_halfwidth_rad','wavefront','nodes','rtol']
    check(operation!=='build' && Array.isArray(receivers) && receivers.length>0 &&
      receivers.length<=16 && receivers.every(r=>r && typeof r==='object' &&
        !Array.isArray(r) && Object.keys(r).every(k=>keys.includes(k))),
      'Supply 1..16 receiver settings without device or irradiance when solving')
  }
  check([wavelength_nm,pixel_nm,background_n,irradiance_W_m2].every(positive),
    'Expected positive wavelength, pitch, index and irradiance')
  check(Array.isArray(periods) && periods.length===2 &&
    [...periods,subdivision].every(n=>Number.isSafeInteger(n) && n>0),
    'Expected positive integer periods [x,y] and subdivision')
  check(Array.isArray(jones) && jones.length===2 && jones.every(z=>
    Array.isArray(z) && z.length===2 && z.every(Number.isFinite)) &&
    Math.abs(abs2(jones[0])+abs2(jones[1])-1)<=1e-12,'Expected normalized complex [p,s]')
  check(['compare','finite','build'].includes(operation),'Use compare, finite or build')
  check(Number.isFinite(angle_deg) && Math.abs(angle_deg)<90 && Number.isFinite(azimuth_deg),
    'Use finite angles and |angle_deg| < 90')
  const [nx,ny]=periods
  const count=nx*ny
  check(Number.isSafeInteger(count),'Out of range tile count')
  check(layers===undefined || (indices===undefined && depth_pixels===undefined &&
    Array.isArray(layers) && layers.length>0 && layers.length<=12),
    'Specify indices and optional depth_pixels or 1..12 layers')
  const profiles=layers===undefined?[{indices,depth_pixels}]:layers
  const first=profiles[0]?.indices
  const sx=first?.[0]?.length, sy=first?.length
  const period_nm=sx*pixel_nm, period_y_nm=sy*pixel_nm
  function shift(pair) {
    check(Array.isArray(pair) && pair.length===2,'Use shift_pixels [x,y]')
    return pair.map(v=>{
      check(Number.isFinite(v) && Number.isSafeInteger(v*subdivision) && Math.abs(v)<=128,
        'Shifts must align to subdivision and be within 128 pixels')
      return v*subdivision
    })
  }
  function pattern(indices) {
    check(Array.isArray(indices) && indices.length===sy && sx>0 && sx<=128 && sy<=128 &&
      indices.every(row=>Array.isArray(row) && row.length===sx),
      'Use a common pixel grid for all layers')
    const active=[]
    const grid=indices.map((row,y)=>row.map((value,x)=>{
      const n=resolve(value)
      check(positive(n) || (Array.isArray(n) && n.length===2 && positive(n[0]) &&
        Number.isFinite(n[1]) && n[1]>=0),'Expected passive n or [n,k]')
      const [real,imag]=Array.isArray(n)?n:[n,0]
      if (real!==background_n || imag!==0) active.push({x,y,n})
      return n
    }))
    return {indices:grid,active}
  }
  let depth=0
  const stack=profiles.map(profile=>{
    check(profile && Object.keys(profile).every(k=>['indices','depth_pixels','shift_pixels'].includes(k)),
      'Each layer accepts indices, depth_pixels and shift_pixels')
    const {indices,depth_pixels:d=1,shift_pixels=[0,0]}=profile
    check(Number.isSafeInteger(d) && d>0 && Number.isSafeInteger((depth+d)*subdivision),
      'Use positive integer depth_pixels within lattice range')
    const start=depth
    depth+=d
    return {start,d,...pattern(indices),offset:shift(shift_pixels),omitted:new Set(),changes:new Map()}
  })
  check(Array.isArray(missing),'Expected missing array')
  for (const entry of missing) {
    check(Array.isArray(entry) && [2,3].includes(entry.length) &&
      entry.every((v,i)=>Number.isSafeInteger(v) && v>=0 && v<[nx,ny,stack.length][i]),
      'Expected missing [x,y] or [x,y,layer] within patch')
    const [x,y,l]=entry, id=y*nx+x
    for (const layer of l===undefined ? stack : [stack[l]]) {
      check(!layer.omitted.has(id),'Overlapping missing entries')
      layer.omitted.add(id)
    }
  }
  check(Array.isArray(overrides),'Expected overrides array')
  for (const entry of overrides) {
    check(entry && Object.keys(entry).every(k=>['at','indices','shift_pixels'].includes(k)) &&
      Array.isArray(entry.at) && entry.at.length===3 &&
      entry.at.every((v,i)=>Number.isSafeInteger(v) && v>=0 && v<[nx,ny,stack.length][i]) &&
      (entry.indices!==undefined || entry.shift_pixels!==undefined),
      'Override needs at [x,y,layer] and indices or shift_pixels')
    const {at:[x,y,l],indices,shift_pixels=[0,0]}=entry
    const tile=y*nx+x, layer=stack[l]
    check(!layer.omitted.has(tile) && !layer.changes.has(tile),'Overlapping tile edits')
    const active=indices===undefined?layer.active:pattern(indices).active
    layer.changes.set(tile,{active,delta:shift(shift_pixels)})
  }
  const pitch_nm=pixel_nm/subdivision
  const geometry=stack.map(({indices,d,offset:[x,y]})=>({indices,thickness_nm:d*pixel_nm,
    ...(x?{shift_x_nm:x*pitch_nm}:{}),...(y?{shift_y_nm:y*pitch_nm}:{})}))
  if (supported && support.gap_nm>0) geometry.push({indices:[[background_n]],thickness_nm:support.gap_nm})
  const unit={task:'crossed',wavelength_nm,period_nm,period_y_nm,harmonics,
    ...(layers===undefined && !supported?geometry[0]:{layers:geometry}),angle_deg,azimuth_deg,
    incident_n:background_n,substrate_n:support?.n??background_n}
  const periodic=operation==='compare'?crossed(unit):null
  // The finite branch also works at a periodic order cutoff.
  const theta=angle_deg*Math.PI/180, phi=(azimuth_deg%360)*Math.PI/180
  const s=Math.sin(phi), c=Math.cos(phi), st=Math.sin(theta), ct=Math.cos(theta)
  const incident=periodic?.incident??{direction:[c*st,s*st,ct],
    p_axis:[c*ct,s*ct,-st],s_axis:[-s,c,0]}
  const {direction,p_axis,s_axis}=incident
  const polarization=p_axis.map((p,i)=>add(mul([p,0],jones[0]),mul([s_axis[i],0],jones[1])))
  const cell_W=period_nm*period_y_nm*direction[2]*irradiance_W_m2*1e-18
  check(positive(cell_W*count),'Out of range projected footprint')
  let cubes=0
  for (const {d,active,omitted,changes} of stack) {
    let occupied=active.length*(count-omitted.size-changes.size)
    for (const item of changes.values()) occupied+=item.active.length
    cubes+=occupied*d*subdivision**3
  }
  check(Number.isSafeInteger(cubes),'Cube count out of range')
  const result={source,operation,period_nm,period_y_nm,front_nm:0,back_nm:depth*pixel_nm,missing,
    cell_W,footprint_W:cell_W*count,cubes,pitch_nm,incident,
    warnings:['cube_refinement_required','finite_cross_sections_only']}
  if (focused) {
    if (support.support_layers) result.support_layers=support.support_layers
    delete result.cell_W
    delete result.footprint_W
    result.incident={side:'substrate',glass_pupil:support.glass_pupil,
      polarization:support.polarization??'x',reference_W_m2:irradiance_W_m2}
    result.warnings=['cube_refinement_required','glass_pupil_reference_scale']
  }
  if (support?.gap_nm===0) result.warnings.push('contact_site_sampling_requires_mesh_check')
  if (supported) result.interface_z_nm=result.back_nm+support.gap_nm
  result.finite_solver=supported?'subvoxel':useDipoles?'voxeliter':'cubewave'
  if (useDipoles || supported) result.warnings.push('point_dipoles_require_small_kd')
  if (evaluated.size) result.indices_at_wavelength=Object.fromEntries(evaluated)
  if (periodic) {
    const orders=periodic.orders.map(o=>{
      const amplitude=o.jones.map(([a,b])=>add(mul(a,jones[0]),mul(b,jones[1])))
      const fraction=abs2(amplitude[0])+abs2(amplitude[1])
      return {...o,amplitude,fraction}
    })
    const total=side=>orders.reduce((v,o)=>v+(o.side===side ? o.fraction : 0),0)
    const R=total('R'),T=total('T'),A=1-R-T
    result.periodic={R,T,A,orders,harmonics,minimum_loss:periodic.minimum_loss,
      absorption_W:A*cell_W*count,warnings:periodic.warnings}
    result.warnings.unshift('harmonic_refinement_required')
  }
  if (!focused && (export_models || operation==='build')) result.periodic_model=unit
  if (missing.length && (periodic || result.periodic_model))
    result.warnings.push('periodic_reference_ignores_missing_tiles')
  if (overrides.length && (periodic || result.periodic_model))
    result.warnings.push('periodic_reference_ignores_local_overrides')
  const fail=reason=>({...result,status:'over_budget',reason})
  const maxTiles=useDipoles?8192:Math.max(64,maxCells)
  if (cubes>maxCells || count>maxTiles)
    return fail(`Reduce patch size or subdivision to ${maxCells} occupied cubes and ${maxTiles} tiles`)
  const kd=2*Math.PI*background_n/wavelength_nm*pitch_nm
  if (!supported && !useDipoles && operation!=='build' && cubes && (kd<1e-4 || kd>2)) return {...result,status:"unsupported",reason:"Require .0001 ≤ host kd ≤ 2"}
  const cells=[],owners=[],used=new Set()
  for (let j=0;j<ny;j++) for (let i=0;i<nx;i++) {
    const tile=j*nx+i
    stack.forEach(({active,omitted,start,d,offset,changes},layer)=>{
      if (omitted.has(tile)) return
      const edit=changes.get(tile)
      const [dx,dy]=offset.map((v,k)=>v+(edit?.delta[k]??0))
      for (const {x,y,n} of edit?.active??active) {
        for (let u=0;u<subdivision;u++) for (let v=0;v<subdivision;v++) {
          for (let k=start*subdivision;k<(start+d)*subdivision;k++) {
            const ijk=[(i*sx+x)*subdivision+u+dx,(j*sy+y)*subdivision+v+dy,k]
            check(!used.has(ijk.join()),'Shifted occupied cubes overlap')
            used.add(ijk.join())
            cells.push({ijk,n})
            owners.push({tile,layer,pixel:[x,y]})
          }
        }
      }
    })
  }
  for (let axis=0;!useDipoles && axis<3;axis++) {
    const pos=cells.map(c=>c.ijk[axis])
    if (Math.max(...pos)-Math.min(...pos)>256) return fail('Cube span exceeds 256 pitches')
  }
  const origin_nm=[(pitch_nm-nx*period_nm)/2,(pitch_nm-ny*period_y_nm)/2,pitch_nm/2]
  if (temperature_field!==undefined) {
    check(focused,'Temperature return requires focused finite operation')
    result.thermal_sites=thermalSites(temperature_field,cells,owners,stack.length,background_n,tables,wavelength_nm)
  }
  const lattice={wavelength_nm,background_n,pitch_nm,cells,origin_nm,direction,polarization}
  const finite=supported?
    require('./patch_support.cjs')(lattice,support,result.interface_z_nm,angle_deg,azimuth_deg,jones,depth*subdivision):
    useDipoles?{task:'voxeliter',...lattice,...iterative}:
    {task:'cubewave',...lattice,nodes:nodes===undefined?5:nodes,
      polar_nodes:polar_nodes===undefined?8:polar_nodes,rtol:rtol===undefined?1e-5:rtol}
  if (focused) {
    check(cubes>0,'Focused illumination requires an occupied patch')
    delete finite.angle_deg
    delete finite.incident_azimuth_deg
    finite.polarization=support.polarization??'x'
  }
  if (displacement_field!==undefined) {
    const {source,sites}=displacement_field
    check(focused && typeof source==='string' && source.trim() && Array.isArray(sites) &&
      sites.length===cells.length,'Use one sourced displacement per occupied focused site')
    const bySite=new Map()
    for(const {ijk,delta_nm} of sites) {
      check(Array.isArray(ijk) && ijk.length===3 && ijk.every(Number.isSafeInteger) &&
        Array.isArray(delta_nm) && delta_nm.length===3 && delta_nm.every(Number.isFinite),
        'Supply lattice coordinates and finite displacement vectors')
      bySite.set(ijk.join(),delta_nm)
    }
    finite.center_shifts_nm=cells.map(({ijk})=>{
      check(bySite.has(ijk.join()),'Missing registered site displacement')
      const [x,y,z]=bySite.get(ijk.join())
      return [x,-y,-z]
    })
    result.warnings.push('heat_on_reference_lattice')
  }
  if (export_models || operation==='build') result.finite_model=cubes?finite:null
  if (operation==='build') {
    const voxel_model=!supported && cubes && cubes<=64?{task:'voxel',...lattice}:null
    return {...result,status:'built',voxel_model,owners,
      warnings:[...result.warnings,'solver_limits_unchecked']}
  }
  const solveFinite=supported?require('./subvoxel.cjs'):useDipoles?require('./voxeliter.cjs'):cubewave
  const solved=cubes ? solveFinite(finite) : {status:'computed',moments:[],scattering_nm2:0,
    ...(supported?{work_nm2:0}:{extinction_nm2:0}),absorption_nm2:0,balance_error_nm2:0,diagnostics:{empty:true}}
  if (!solved.moments) {
    if (solved.status==='over_budget')
      return {...fail(useDipoles?'FFT workspace exceeded':'Too many distinct cube displacements'),
        finite_diagnostics:solved}
    return {...result,status:'unresolved',finite_diagnostics:solved}
  }
  const status=supported?(solved.status==='computed' && (!focused || solved.beam.status==='computed')?'computed':'unresolved'):
    useDipoles && cubes?(solved.status==='converged'?'computed':'unresolved'):solved.status
  const scale=irradiance_W_m2*1e-18
  const tiles=Array.from({length:count},(_,k)=>{
    const x=k%nx, y=Math.floor(k/nx)
    const missing_layers=stack.flatMap(({omitted},l)=>omitted.has(k)?[l]:[])
    return {x,y,missing_layers,center_xy_nm:[(x+.5-nx/2)*period_nm,(y+.5-ny/2)*period_y_nm],
      layer_W:stack.map(()=>0),edge:x===0||y===0||x===nx-1||y===ny-1,absorption_W:0}
  })
  const layer_W=stack.map(()=>0)
  const sites=solved.moments.map(({ijk,center_nm,absorption_nm2},i)=>{
    const {tile,layer}=owners[i], absorption_W=scale*absorption_nm2
    tiles[tile].absorption_W+=absorption_W
    tiles[tile].layer_W[layer]+=absorption_W
    layer_W[layer]+=absorption_W
    if (supported) {
      ijk=cells[i].ijk
      center_nm=ijk.map((u,a)=>origin_nm[a]+u*pitch_nm)
    }
    const site={...owners[i],ijk,center_nm,absorption_W}
    if (displacement_field) site.optical_center_nm=center_nm.map((v,j)=>v+(j?-1:1)*finite.center_shifts_nm[i][j])
    return site
  })
  const mean=edge=>{
    const list=tiles.filter(t=>t.edge===edge)
    return list.length?list.reduce((v,t)=>v+t.absorption_W,0)/list.length:null
  }
  if (receivers) {
    result.receivers=receivers.map(r=>receiver({...r,device:finite,irradiance_W_m2},solved))
    if (periodic) {
      const aperture=require('./patch_aperture.cjs')
      result.periodic.apertures=receivers.map(r=>aperture(r,result.periodic.orders,result.footprint_W))
      result.warnings.push('periodic_total_and_finite_scattered_power_differ')
    }
    if (result.receivers.some(r=>r.status!=='computed')) result.warnings.push('receiver_unresolved')
  }
  const {moments,...summary}=solved
  if (focused && export_models)
    result.substrate_moments=moments.map(({center_nm,moment_nm3})=>({center_nm,moment_nm3}))
  if (support?.collections) {
    if (periodic) {
      const {annulus}=require('./patch_aperture.cjs')
      result.periodic.collections=support.collections.map(c=>
        annulus(c,result.periodic.orders,result.footprint_W,finite))
      result.warnings.push('periodic_total_and_finite_scattered_power_differ')
    }
    if (solved.collections?.some(c=>c.status!=='computed' || (c.receive && c.receive.status!=='computed')))
      result.warnings.push('receiver_unresolved')
  }
  if (periodic && support?.collection) {
    result.periodic.collection=require('./patch_aperture.cjs').annulus(
      support.collection,result.periodic.orders,result.footprint_W,finite)
    result.warnings.push('periodic_total_and_finite_scattered_power_differ')
  }
  const absorption_W=scale*solved.absorption_nm2
  return {...result,status,finite:{...summary,absorption_W,tiles,layer_W,sites,
    mean_edge_W:mean(true),mean_interior_W:mean(false),scattering_W:scale*solved.scattering_nm2,
    ...(supported?{work_W:scale*solved.work_nm2}:{extinction_W:scale*solved.extinction_nm2}),
    balance_error_W:scale*solved.balance_error_nm2},
    ...(periodic?{finite_minus_periodic_W:absorption_W-result.periodic.absorption_W}:{})}
}
