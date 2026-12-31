'use strict'

const voxeliter = require('./voxeliter.cjs')
const voxel = require('./voxel.cjs')

function check(ok, message) {
  if (!ok) throw new RangeError(message)
}

const vec3 = a => Array.isArray(a) && a.length===3 && a.every(Number.isFinite)
const dot = (a,b) => a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
const cross = ([x,y,z],[a,b,c]) => [y*c-z*b,z*a-x*c,x*b-y*a]

function checkAxes(axes) {
  check(Array.isArray(axes) && axes.length===3 && axes.every(vec3), 'Provide three bench vectors')
  axes.forEach((axis,i) => axes.forEach((other,j) => {
    check(Math.abs(dot(axis,other)-(i===j ? 1 : 0))<=1e-12, 'Axes must be orthonormal')
  }))
  check(dot(cross(axes[0],axes[1]),axes[2])>0, 'Expected right-handed axes')
}

function centroid(points,powers,total,origin) {
  if (total===0) return null
  const c = origin.map((x,j) => x+points.reduce((s,p,i) =>
    s+(p[j]-x)*(powers[i]/total),0))
  check(vec3(c),'Unresolved power centroid')
  return c
}

function audit(values,total) {
  const error = values.reduce((sum,v) => sum+v,0)-total
  check(Number.isFinite(error) && Math.abs(error)<=1e-10*total,'Power mapping mismatch')
  return error
}

// Accept only complete, resolved focused exposures. A clipped spectral
// sum can still be inspected offline but is not a full thermal load.
function focusedPatch(device) {
  const {status,source,pitch_nm,sites,periods,ledger,covered_weight,missing_weight}=device
  check(status==='computed' && missing_weight===0 && Math.abs(covered_weight-1)<=1e-12 &&
    typeof source==='string' && source.trim() && Number.isFinite(pitch_nm) && pitch_nm>0 &&
    Array.isArray(periods) && periods.length===2 && periods.every(v=>Number.isSafeInteger(v)&&v>0) &&
    ledger?.status==='computed' && Array.isArray(ledger.layer_W) && ledger.layer_W.length>0 &&
    Array.isArray(sites) && sites.length>0,'Expected complete focused absorption')
  const {work_W,scattering_W,absorption_W,layer_W}=ledger
  check([work_W,scattering_W,absorption_W,...layer_W].every(v=>Number.isFinite(v)&&v>=0),
    'Expected nonnegative focused powers')
  const seen=new Set(), layers=layer_W.map(()=>0)
  let origin
  for (const {ijk,center_nm,tile,layer,absorption_W:w} of sites) {
    check(vec3(ijk) && ijk.every(Number.isSafeInteger) && !seen.has(ijk.join()) && vec3(center_nm) &&
      Number.isSafeInteger(layer) && layer>=0 && layer<layers.length &&
      Number.isSafeInteger(tile) && tile>=0 && tile<periods[0]*periods[1] &&
      Number.isFinite(w) && w>=0,'Invalid or duplicate patch site')
    seen.add(ijk.join())
    const offset=center_nm.map((v,j)=>v-pitch_nm*ijk[j])
    origin??=offset
    check(offset.every((v,j)=>Math.abs(v-origin[j])<=1e-10*pitch_nm),'Inconsistent patch centers')
    layers[layer]+=w
  }
  audit(layer_W,absorption_W)
  layers.forEach((w,i)=>audit([w],layer_W[i]))
  const balance_error_W=work_W-scattering_W-absorption_W
  return {status,source,pitch_nm,finite_solver:'focused_absorption',
    warnings:['replayed_focus','cube_refinement_required'],
    finite:{sites,absorption_W,layer_W,work_W,scattering_W,balance_error_W}}
}

function patchConversion(local_conversion,device,finite) {
  const {sites}=finite
  const {source:label,layer_fractions,overrides=[],...unknown}=local_conversion
  const fraction=v=>Number.isFinite(v)&&v>=0&&v<=1
  check(typeof label==="string" && label.trim() && !Object.keys(unknown).length &&
    Array.isArray(layer_fractions) && layer_fractions.length===finite.layer_W.length &&
    layer_fractions.every(fraction) && Array.isArray(overrides),
    "Provide provenance and one heat fraction per nominal layer")
  const byTile=new Map()
  for(const {at,value,...extra} of overrides) {
    check(!Object.keys(extra).length && Array.isArray(at) && at.length===3 &&
      at.every(Number.isSafeInteger) && fraction(value),"Use [tile_x,tile_y,layer] and a heat fraction")
    const [x,y,l]=at
    const tile=x+device.periods[0]*y
    const key=tile+","+l
    check(x>=0 && x<device.periods[0] && y>=0 && y<device.periods[1] && !byTile.has(key) &&
      sites.some(m=>m.tile===tile && m.layer===l),"Heat override must target a unique occupied tile-layer")
    byTile.set(key,value)
  }
  const fractions=sites.map(m=>[byTile.get(m.tile+","+m.layer)??layer_fractions[m.layer]])
  return {source:label,layer_fractions,overrides,fractions}
}

module.exports = function voxelheat({
  device, source, focus, local_conversion, octant_heat=false, irradiance_W_m2, origin_m, axes_bench, sheet_z_m, balance_rtol=1e-8
}) {
  check(typeof source==='string' && source.trim(),'Missing source provenance')
  const replay=device?.task==="focused_absorption"
  if (!replay && focus===undefined && device?.task!=="array_patch") check(Number.isFinite(irradiance_W_m2) && irradiance_W_m2>=0,'Expected nonnegative irradiance')
  check(Number.isFinite(balance_rtol) && balance_rtol>=0,'Invalid balance_rtol')
  check(vec3(origin_m),'Provide bench location of local optical origin')
  checkAxes(axes_bench)
  check(sheet_z_m===undefined || Number.isFinite(sheet_z_m),'Invalid local sheet coordinate')
  if (replay || device?.task==="array_patch") {
    check(focus===undefined && octant_heat===false &&
      irradiance_W_m2===undefined && (device.operation??"finite")==="finite",
      "Use a finite patch with irradiance on device alone")
    const patch=replay?focusedPatch(device):require("./array_patch.cjs")({...device,operation:"finite"})
    const {status,finite_solver,source:patch_source,warnings,reason,finite,finite_diagnostics}=patch
    const optical={solver:"array_patch",finite_solver,status,patch_source,warnings,reason,finite_diagnostics}
    if(status!=="computed") return {status:"optical_unresolved",optical,volume:null,heat:null,projection:null}
    const {sites,absorption_W,scattering_W,work_W,extinction_W,balance_error_W,balance_error_nm2}=finite
    const input_W=work_W??extinction_W
    const pitch=patch.pitch_nm*1e-9
    check([absorption_W,scattering_W,input_W,balance_error_W,pitch**3].every(Number.isFinite)
      && pitch**3>0,"Unresolved patch power or cell volume")
    optical.owners=sites.map(({tile,layer,pixel})=>({tile,layer,pixel}))
    optical.layer_W=finite.layer_W
    if(local_conversion!==undefined) {
      if (replay && local_conversion.spectrum!==undefined) {
        const {spectrum,...extra}=local_conversion
        const wavelengths_nm=device.wavelengths_nm
        check(!Object.keys(extra).length && Array.isArray(wavelengths_nm) && wavelengths_nm.length>0 &&
          wavelengths_nm.every(w=>Number.isFinite(w)&&w>0) && new Set(wavelengths_nm).size===wavelengths_nm.length &&
          Array.isArray(spectrum) && spectrum.length===wavelengths_nm.length,
          "Provide one conversion per covered wavelength")
        const byLine=new Map(spectrum.map(({wavelength_nm,...line})=>[wavelength_nm,line]))
        const lines=wavelengths_nm.map(w=>{
          check(byLine.has(w),"Missing conversion for focused wavelength")
          return patchConversion(byLine.get(w),device,finite)
        })
        const fractions=sites.map((m,i)=>{
          check(Array.isArray(m.spectral_W) && m.spectral_W.length===lines.length &&
            m.spectral_W.every(v=>Number.isFinite(v)&&v>=0),"Invalid spectral absorption")
          return lines.map(line=>line.fractions[i][0])
        })
        local_conversion={spectrum,wavelengths_nm,fractions}
      } else local_conversion=patchConversion(local_conversion,device,finite)
    }
    const resolved=Math.abs(balance_error_W)<=balance_rtol*Math.max(Math.abs(input_W),scattering_W+absorption_W)
    return mapHeat({moments:sites,power_W:sites.map(m=>m.absorption_W),absorbed_W:absorption_W,
      supply:work_W===undefined?{extinction_W}:{work_W},scattering_W,balance_error_W,balance_error_nm2,
      pitch,result:finite,local_conversion,source,origin_m,axes_bench,sheet_z_m,balance_rtol,optical,resolved})
  }
  const sphere=device?.sphere!==undefined
  if (sphere) {
    check(device.task==='voxeliter'&&device.cells===undefined&&sheet_z_m===undefined,
      'Partial spheres require voxeliter without explicit cells or sheet projection')
  } else {
    check(Array.isArray(device?.cells)&&device.cells.every(c=>c&&c.fill_fraction===undefined&&
      c.material_volume_nm3===undefined&&c.fill===undefined),'Expected complete cubic cells')
  }
  const solver = device.task===undefined ? 'voxel' : device.task
  check(['voxel','voxeliter','cubewave'].includes(solver),'Expected voxel, voxeliter or cubewave')
  check(typeof octant_heat==="boolean" && (!octant_heat ||
    (solver==="cubewave" && device.refine_ijk?.length)), "Octant heat needs local cubewave refinement")
  if(local_conversion!==undefined) {
    const {source:label,fractions}=local_conversion
    check(solver==='cubewave'&&typeof label==='string'&&label.trim()&&
      Array.isArray(fractions)&&fractions.length===device.cells.length,
      'Use sourced cubewave conversion fractions in parent order')
    fractions.forEach((row,i)=>{
      const count=device.cells[i].oriented_lorentz?.terms?.length??1
      check(Array.isArray(row)&&row.length===count&&row.every(v=>Number.isFinite(v)&&v>=0&&v<=1),
        'Use one heat fraction per oscillator or a single fraction for an isotropic cell')
    })
  }
  let beam
  if (focus!==undefined) {
    check(solver==='voxeliter' && irradiance_W_m2===undefined && focus &&
      typeof focus==='object' && !Array.isArray(focus),'Supply focus alone with voxeliter')
    beam=require('./voxfocus.cjs').solution({...focus,source,fields:false,device:{...device,balance_rtol}})
    irradiance_W_m2=beam.result?.reference_W_m2
  }
  const result = solver==='cubewave'?require('./cubewave.cjs')(device):beam?beam.out:solver==='voxeliter'
    ? voxeliter({...device,fields:false,balance_rtol}) : voxel({...device,fields:false})
  const {status,iterations,matvecs,budget,residual,history} = result
  const optical = solver==='voxeliter'
    ? {solver,status,iterations,matvecs,budget,residual,history} : {solver}
  if(solver==='cubewave'){
    Object.assign(optical,{status,diagnostics:result.diagnostics})
    if(status!=="computed")return {status:"optical_unresolved",optical,volume:null,heat:null,projection:null}
  }
  if (solver==='voxeliter' && !result.moments)
    return {status:'optical_unresolved',optical,volume:null,heat:null,projection:null}
  const {moments:parents,extinction_nm2,scattering_nm2,absorption_nm2,balance_error_nm2} = result
  // A common half-pitch grid lets the existing intersection kernel
  // consume mixed resolutions without counting parents twice.
  const moments = octant_heat ? parents.flatMap(parent=>{
    const pieces=parent.children??Array.from({length:8},(_,i)=>{
      const octant=[i>>2,(i>>1)&1,i&1]
      return {octant,center_nm:parent.center_nm.map((v,j)=>v+(octant[j]-.5)*device.pitch_nm/2),
        absorption_nm2:parent.absorption_nm2/8,
        oscillator_nm2:parent.oscillator_nm2?.map(x=>x/8)}
    })
    return pieces.map(m=>{
      const ijk=parent.ijk.map((v,j)=>2*v+m.octant[j])
      check(ijk.every(Number.isSafeInteger),"Unresolved half-pitch index")
      return {ijk,absorption_nm2:m.absorption_nm2,oscillator_nm2:m.oscillator_nm2,center_nm:m.center_nm}
    })
  }) : parents
  if(octant_heat)optical.heat_pitch_nm=device.pitch_nm/2
  const scale = irradiance_W_m2*1e-18
  const absorbed_W = absorption_nm2*scale
  const extinction_W = extinction_nm2*scale
  const scattering_W = scattering_nm2*scale
  const balance_error_W = extinction_W-scattering_W-absorbed_W
  const pitch = (sphere?result.sphere.pitch_nm:device.pitch_nm)*1e-9/(octant_heat?2:1)
  const cell_volume_m3 = pitch**3
  check([absorbed_W,extinction_W,scattering_W,balance_error_W,cell_volume_m3].every(Number.isFinite)
    && cell_volume_m3>0,'Unresolved volume or power scale')
  let angular=true
  if (beam) {
    const {cells,...collection}=beam.result
    optical.focus=collection
    angular=Math.abs(collection.balance_error_W)<=balance_rtol*collection.power_W &&
      Math.abs(collection.incident_norm_error)<=balance_rtol &&
      Math.abs(collection.scattering_grid_change_W)<=balance_rtol*scattering_W
    optical.angular_resolved=angular
  }
  const resolved = angular && status!=='power_unresolved' && Math.abs(balance_error_nm2)<=balance_rtol*
    Math.max(Math.abs(extinction_nm2),scattering_nm2+absorption_nm2)
  return mapHeat({moments,power_W:moments.map(m=>m.absorption_nm2*scale),absorbed_W,
    supply:{extinction_W},scattering_W,balance_error_W,balance_error_nm2,
    pitch,result,source,origin_m,axes_bench,sheet_z_m,balance_rtol,optical,resolved,
    sphere,device,octant_heat,local_conversion,scale})
}

function mapHeat({moments,power_W,absorbed_W,supply,scattering_W,balance_error_W,balance_error_nm2,
  pitch,result,source,origin_m,axes_bench,sheet_z_m,balance_rtol,optical,resolved,
  sphere,device,octant_heat,local_conversion,scale}) {
  const cell_volume_m3=pitch**3
  const frame = 'bench'
  const edges = axes_bench.map(axis => axis.map(x => pitch*x))
  function bench([x,y,z]) {
    const p = origin_m.map((v,j) => v+axes_bench[0][j]*x+axes_bench[1][j]*y+axes_bench[2][j]*z)
    check(vec3(p),'Unresolved bench coordinate')
    return p
  }
  const local = moments.map(m => (sphere?m.material_centroid_nm:m.center_nm).map(v => v*1e-9))
  const points_m = local.map(bench)
  let total_W=absorbed_W,conversion
  if(local_conversion!==undefined) {
    const other_W=[],absorbed_by_term_W=[]
    moments.forEach((m,i)=>{
      const f=local_conversion.fractions[octant_heat?Math.floor(i/8):i]
      const parts=local_conversion.spectrum && optical.finite_solver==="focused_absorption"?m.spectral_W:
        m.oscillator_nm2?m.oscillator_nm2.map(v=>v*scale):[power_W[i]]
      audit(parts,power_W[i])
      absorbed_by_term_W.push(parts)
      power_W[i]=parts.reduce((s,x,j)=>s+x*f[j],0)
      other_W.push(parts.reduce((s,x,j)=>s+x*(1-f[j]),0))
    })
    total_W=power_W.reduce((s,v)=>s+v,0)
    const total_other_W=other_W.reduce((s,v)=>s+v,0)
    conversion={...local_conversion,absorbed_W,absorbed_by_term_W,other_W,total_other_W,
      partition_error_W:audit([total_W,total_other_W],absorbed_W)}
  }
  const volumes = moments.map(m=>sphere?m.material_volume_nm3*1e-27:cell_volume_m3)
  check(volumes.every(v=>Number.isFinite(v)&&v>0),'Unresolved occupied volumes')
  const density_W_m3 = power_W.map((w,i) => w/volumes[i])
  check(density_W_m3.every(v => Number.isFinite(v) && v>=0),'Nonphysical density')
  const volume = {frame,source,points_m,power_W,total_W,density_W_m3,
    ijk:moments.map(m => m.ijk),centroid_m:centroid(points_m,power_W,total_W,origin_m)}
  if (sphere) {
    const radius_m=device.sphere.radius_nm*1e-9
    const center_m=bench(result.sphere.center_nm.map(v=>v*1e-9))
    const optical_points_m=moments.map(m=>bench(m.center_nm.map(v=>v*1e-9)))
    const occupied_m3=volumes.reduce((a,b)=>a+b,0)
    const optical_centroid_m=centroid(optical_points_m,power_W,total_W,origin_m)
    Object.assign(volume,{geometry:'sphere_parts',center_m,radius_m,axes_bench,
      diameter_cells:result.sphere.diameter_cells,material_volume_m3:volumes,
      occupied_m3,volume_error_m3:occupied_m3-4*Math.PI*radius_m**3/3,
      optical_points_m,optical_centroid_m,
      optical_shift_m:optical_centroid_m?.map((x,i)=>x-volume.centroid_m[i])??null})
  } else Object.assign(volume,{cell_volume_m3,edges_m:edges})
  const output = {optical,volume,...(conversion?{conversion}:{}),heat:null,projection:null,...supply,scattering_W,balance_error_W,
    mapping_error_W:audit(power_W,total_W),
    density_error_W:audit(density_W_m3.map((q,i) => q*volumes[i]),total_W),
    diagnostics:{...result.diagnostics,...(octant_heat?{heat_pitch_nm:device.pitch_nm/2}:{}),balance_error_nm2,balance_rtol,
      cell_radius_m:Math.sqrt(3)*pitch*(sphere?1:.5)},
    status:resolved ? 'volume_only' : 'optical_balance_unresolved'}
  if (!resolved || sheet_z_m===undefined) return output

  // Physics accepts nonoverlapping, coplanar finite footprints. Collapse
  // the depth direction only on explicit request and keep the source map.
  const columns = new Map()
  let max_projection_m = 0
  moments.forEach(({ijk},i) => {
    const key = ijk[0]+','+ijk[1]
    if (!columns.has(key)) columns.set(key,[])
    columns.get(key).push(i)
    max_projection_m = Math.max(max_projection_m,Math.abs(local[i][2]-sheet_z_m))
  })
  const source_indices = [...columns.values()]
  const centers = source_indices.map(([i]) => bench([local[i][0],local[i][1],sheet_z_m]))
  const watts = source_indices.map(ids => ids.reduce((s,i) => s+power_W[i],0))
  const projected = centroid(centers,watts,total_W,origin_m)
  check(Number.isFinite(max_projection_m),'Projection distance overflow')
  output.heat = {frame,source,points_m:centers,power_W:watts,total_W,cell_edges_m:edges.slice(0,2)}
  output.projection = {sheet_z_m,source_indices,max_projection_m,centroid_m:projected,
    centroid_shift_m:projected && projected.map((x,j) => x-volume.centroid_m[j]),
    mapping_error_W:audit(watts,total_W)}
  // Integrate across each uniform cube, including sheets cutting its interior.
  // The sign is volume minus sheet along the local positive z axis.
  const half=pitch/2
  const depth=source_indices.map(ids=>{
    let signed_W_m=0,absolute_W_m=0,second_W_m2=0
    for(const i of ids){
      const d=local[i][2]-sheet_z_m,w=power_W[i]
      signed_W_m+=w*d
      absolute_W_m+=w*(Math.abs(d)>=half?Math.abs(d):half/2+d*d/(2*half))
      second_W_m2+=w*(d*d+pitch*pitch/12)
    }
    return {signed_W_m,absolute_W_m,second_W_m2}
  })
  const totals={}
  for(const key of ["signed_W_m","absolute_W_m","second_W_m2"]){
    totals[key]=depth.reduce((s,row)=>s+row[key],0)
    check(Number.isFinite(totals[key]),"Depth moment overflow")
  }
  output.projection.depth={...totals,columns:depth,
    max_support_distance_m:max_projection_m+half}
  output.status = 'projected'
  return output
}
