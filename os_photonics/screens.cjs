'use strict';

const waves = require('./waves.cjs');
const list = (a,n) => Array.isArray(a) && a.length === n;
const multiply = ([a,b],[c,d]) => [a*c-b*d,a*d+b*c];

function keys(obj, allowed) {
  if (!obj || typeof obj !== 'object' || Array.isArray(obj) ||
      Object.keys(obj).some(k => !allowed.includes(k)))
    throw Error('unexpected screen parameters, expected ' + allowed.join(', '));
}

function apply(grid, mask, jones) {
  const h=grid.length, w=grid[0].length;
  if (!list(mask,h) || !mask.every(row=>list(row,w)))
    throw Error('screen must match input grid');
  const out=grid.map(row=>row.map(()=>null));
  for (let y=0;y<h;y++) for (let x=0;x<w;x++) {
    const a=mask[y][x];
    const values=grid[y][x];
    const n=values.length;
    const pair=v=>list(v,2) && v.every(Number.isFinite);
    if (!jones) {
      if (!pair(a)) throw Error('expected complex amplitude');
      out[y][x]=values.map(v=>multiply(a,v));
    } else {
      if (n!==2 || !list(a,2) || !a.every(row=>list(row,2) && row.every(pair)))
        throw Error('expected vector field and complex 2x2 Jones matrix per pixel');
      out[y][x]=a.map(row=>{
        const [u,v]=row.map((coef,i)=>multiply(coef,values[i]));
        return [u[0]+v[0],u[1]+v[1]];
      });
    }
  }
  return out;
}

// Independent normally illuminated columns, referenced to a common exit plane.
function coating(map, wavelength_nm, host, crystal) {
  keys(map,['stacks','labels']);
  const {stacks,labels}=map;
  if (!Array.isArray(stacks) || !stacks.length || !Array.isArray(labels))
    throw Error('expected film stacks and label grid');
  const depths=stacks.map(layers=>{
    if (!Array.isArray(layers)) throw Error('expected layer array');
    return layers.reduce((d,layer)=>{
      keys(layer, crystal ? ['axis','n_o','n_e','principal_axes','principal_n','bias_axis',
        'n_plus','n_minus','n_parallel','oriented_lorentz','thickness_nm'] : ['n','thickness_nm']);
      if (!Number.isFinite(layer.thickness_nm) || layer.thickness_nm<0)
        throw Error('invalid film thickness');
      return d+layer.thickness_nm;
    },0);
  });
  const depth_nm=depths.reduce((a,b)=>Math.max(a,b),0);
  const columns=stacks.map((layers,i)=>{
    const padding_nm=depth_nm-depths[i];
    if (crystal) {
      const pad={n_o:host,n_e:host,axis:[0,0,1],thickness_nm:padding_nm};
      const response=require('./oblique.cjs')({wavelength_nm,incident_n:host,substrate_n:host,
        layers:padding_nm?[...layers,pad]:layers});
      return {padding_nm,...response};
    }
    const {t,R,T,A,balance_error,indices}=require('./film.cjs')({
      wavelength_nm,incident_n:host,substrate_n:host,polarization:'s',
      layers:padding_nm ? [...layers,{n:host,thickness_nm:padding_nm}] : layers
    });
    return {padding_nm,t,R,T,A,balance_error,indices};
  });
  const mask=labels.map(row=>{
    if (!Array.isArray(row)) throw Error('expected film label row');
    return row.map(i=>{
      if (!Number.isInteger(i) || i<0 || i>=columns.length)
        throw Error('unknown film label');
      return columns[i].t;
    });
  });
  return {mask,report:{depth_nm,columns}};
}

module.exports = function screens(input) {
  keys(input,['task','wavelength_nm','dx_nm','dy_nm','n','field','ex','ey','steps','field_unit_v_m']);
  const {wavelength_nm,dx_nm,dy_nm,n,field,ex,ey,steps}=input;
  if (!Array.isArray(steps) || !steps.length) throw Error('expected nonempty steps');
  const geometry={wavelength_nm,dx_nm,dy_nm,n};
  let current={field,ex,ey};
  const {field_unit_v_m}=input;
  const flux=field_unit_v_m===undefined?undefined:{field_unit_v_m};
  const {diagnostics:incident,vector_flux:start}=waves({...geometry,...current,z_nm:0,vector_flux:flux});
  if (start) incident.forward_W=start.forward_w;
  const planes=[], saved=[];
  let z=0, host=incident.host?.phase_index ?? n ?? 1;
  for (const [i,step] of steps.entries()) {
    keys(step,['mask','jones','film_map','crystal_map','stack','gap_nm','save','detector']);
    const {film_map,crystal_map,stack,gap_nm,save=false}=step;
    if (typeof save!=='boolean' || [step.mask,step.jones,film_map,crystal_map,stack].filter(v=>v!==undefined).length>1)
      throw Error('expected boolean save and at most one screen per step');
    const film=film_map===undefined ? null :
      coating(film_map,wavelength_nm,host);
    const crystal=crystal_map===undefined ? null :
      coating(crystal_map,wavelength_nm,host,true);
    const mask=film ? film.mask : step.mask;
    const jones=crystal ? crystal.mask : step.jones;
    let next=current.field ? {field:current.field} : {ex:current.ex,ey:current.ey};
    let uniform, reflection;
    if (stack!==undefined) {
      keys(stack,['layers','exit_n']);
      const {layers,exit_n=geometry.n}=stack;
      if (next.field || !Array.isArray(layers)) throw Error('stack needs vector fields and layers');
      const substrate_n=waves.transparentHost(exit_n,wavelength_nm)?.phase_index ??
        (exit_n===undefined ? 1 : exit_n);
      if (!Number.isFinite(substrate_n)||substrate_n<=0) throw Error('transparent exit required');
      const spec={wavelength_nm,incident_n:host,substrate_n,layers};
      const dark=[next.ex,next.ey].every(g=>g.every(row=>row.every(([a,b])=>a===0&&b===0)));
      let solution;
      if (dark) {
        require('./film.cjs')({...spec,polarization:'s'});
        const zero={...next,ez:next.ex};
        solution={transmitted:zero,reflected:zero,input_power_w:0,R:null,T:null,A:null,
          layer_A:layers.map(()=>null),balance_error:null,diagnostics:{status:'dark_input'}};
      } else {
        solution=require('./pupil.cjs')({...next,dx_nm,dy_nm,...spec});
      }
      const {transmitted,reflected,input_power_w,...response}=solution;
      const depth_nm=layers.reduce((sum,l)=>sum+l.thickness_nm,0);
      uniform={...response,incident_n:host,exit_n:substrate_n,depth_nm};
      if (flux) {
        const power=input_power_w*field_unit_v_m**2;
        const watts=fraction=>dark?0:power*fraction;
        Object.assign(uniform,{input_W:power,reflected_W:watts(response.R),
          transmitted_W:watts(response.T),layer_absorbed_W:response.layer_A.map(watts)});
      }
      if (save) reflection={z_nm:z,...reflected};
      next={ex:transmitted.ex,ey:transmitted.ey};
      geometry.n=exit_n;
      host=substrate_n;
      z+=depth_nm;
    }
    if (mask!==undefined || jones!==undefined) {
      const grids=Object.values(next);
      const pixels=grids[0].map((row,y)=>row.map((_,x)=>grids.map(g=>g[y][x])));
      const output=apply(pixels,jones!==undefined?jones:mask,jones!==undefined);
      Object.keys(next).forEach((k,c)=>{ next[k]=output.map(row=>row.map(p=>p[c])); });
    }
    if (step.detector!==undefined&&!flux) throw Error('detector needs field_unit_v_m');
    const {diagnostics,vector_flux,...fields}=waves({...geometry,...next,z_nm:gap_nm,
      vector_flux:flux && {...flux,detector:step.detector}});
    if (uniform) diagnostics.stack=uniform;
    if (vector_flux) {
      const {forward_w,detector,closure_w}=vector_flux;
      diagnostics.forward_W=forward_w;
      diagnostics.closure_W=closure_w;
      if (detector) diagnostics.detector=detector;
    }
    if (crystal) diagnostics.crystal_map=crystal.report;
    z+=gap_nm+(film?.report.depth_nm ?? crystal?.report.depth_nm ?? 0);
    if (!Number.isFinite(z)) throw Error('axial distance overflow');
    planes.push({step:i,z_nm:z,...diagnostics,...(film ? {film_map:film.report} : {})});
    if (save) saved.push({step:i,z_nm:z,...fields,...(reflection?{reflection}:{})});
    current=fields;
  }
  return {...current,z_nm:z,saved,diagnostics:{incident,planes}};
};
