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

module.exports = function screens(input) {
  keys(input,['task','wavelength_nm','dx_nm','dy_nm','n','field','ex','ey','steps']);
  const {wavelength_nm,dx_nm,dy_nm,n,field,ex,ey,steps}=input;
  if (!Array.isArray(steps) || !steps.length) throw Error('expected nonempty steps');
  const geometry={wavelength_nm,dx_nm,dy_nm,n};
  let current={field,ex,ey};
  const incident=waves({...geometry,...current,z_nm:0}).diagnostics;
  const planes=[], saved=[];
  let z=0;
  for (const [i,step] of steps.entries()) {
    keys(step,['mask','jones','gap_nm','save']);
    const {mask,jones,gap_nm,save=false}=step;
    if (typeof save!=='boolean' || (mask!==undefined && jones!==undefined))
      throw Error('expected boolean save and at most one screen per step');
    let next=current.field ? {field:current.field} : {ex:current.ex,ey:current.ey};
    if (mask!==undefined || jones!==undefined) {
      const grids=Object.values(next);
      const pixels=grids[0].map((row,y)=>row.map((_,x)=>grids.map(g=>g[y][x])));
      const output=apply(pixels,jones!==undefined?jones:mask,jones!==undefined);
      Object.keys(next).forEach((k,c)=>{ next[k]=output.map(row=>row.map(p=>p[c])); });
    }
    const {diagnostics,...fields}=waves({...geometry,...next,z_nm:gap_nm});
    z+=gap_nm;
    if (!Number.isFinite(z)) throw Error('axial distance overflow');
    planes.push({step:i,z_nm:z,...diagnostics});
    if (save) saved.push({step:i,z_nm:z,...fields});
    current=fields;
  }
  return {...current,z_nm:z,saved,diagnostics:{incident,planes}};
};
