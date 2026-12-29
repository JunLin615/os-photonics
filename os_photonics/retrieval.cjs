'use strict';

const waves = require('./waves.cjs');
const map=(a,fn)=>a.map((row,j)=>row.map((v,i)=>fn(v,j,i)));
const norm=([a,b])=>a*a+b*b;
const conj=([a,b])=>[a,-b];
const pair=(a,p)=>[a*Math.cos(p),a*Math.sin(p)];

function check(grid,h,w,nonnegative) {
  if (!Array.isArray(grid) || grid.length!==h) throw Error('inconsistent grid height');
  for (const row of grid) {
    if (!Array.isArray(row) || row.length!==w) throw Error('inconsistent grid width');
    for (const v of row) if (!Number.isFinite(v) || (nonnegative && v<0))
      throw Error('invalid intensity or initial phase');
  }
}

// Project to the measured amplitude, taking zero phase at an exact null.
function project(field,intensity) {
  return map(field,([x,y],j,i)=>pair(Math.sqrt(intensity[j][i]),x||y?Math.atan2(y,x):0));
}

function metrics(field,plane) {
  let error=0, reference=0;
  const predicted=map(field,(z,j,i)=>{
    const value=norm(z), target=plane.intensity[j][i];
    error+=(value-target)**2;
    reference+=target**2;
    return value;
  });
  if (!Number.isFinite(error) || !Number.isFinite(reference)) throw Error('unresolved residual');
  return {error,reference,predicted};
}

module.exports = function retrieval({wavelength_nm,n=1,dx_nm,dy_nm,planes,source,
                                      initial_phase_rad,max_iterations=50,tolerance=1e-6}) {
  if (typeof source!=='string' || !source.trim()) throw Error('source required');
  if (!Number.isSafeInteger(max_iterations) || max_iterations<0 ||
      !Number.isFinite(tolerance) || tolerance<0) throw Error('invalid stopping criteria');
  if (!Array.isArray(planes) || !planes.length) throw Error('expected intensity planes');
  const anchor=planes.find(p=>p.role==='fit' && p.z_nm===0);
  if (!anchor) throw Error('expected a z=0 fit plane');
  const h=anchor.intensity?.length, w=anchor.intensity?.[0]?.length;
  if (!(h>=1 && w>=1 && h<=128 && w<=128)) throw Error('grid axes require 1..128 samples');
  const seen=new Set(), fit=[];
  for (const p of planes) {
    if (!['fit','holdout'].includes(p.role) || !Number.isFinite(p.z_nm) ||
        p.z_nm<0 || seen.has(p.z_nm)) throw Error('expected distinct distances and fit or holdout roles');
    seen.add(p.z_nm);
    check(p.intensity,h,w,true);
    if (p!==anchor && p.role==='fit') fit.push(p);
  }
  if (!fit.length) throw Error('expected a second fit plane');
  if (initial_phase_rad!==undefined) check(initial_phase_rad,h,w,false);

  let peak=0, row=0, col=0;
  let field=map(anchor.intensity,(value,j,i)=>{
    if (value>peak) { peak=value; row=j; col=i; }
    return pair(Math.sqrt(value),initial_phase_rad?.[j][i]??0);
  });
  if (!peak) throw Error('dark reference plane');
  const propagate=(field,z_nm)=>waves({field,z_nm,wavelength_nm,n,dx_nm,dy_nm}).field;
  const history=[];
  let best, bestIteration, bestError=Infinity;
  for (let step=0;step<=max_iterations;step++) {
    // Score only positive-distance fit planes. The reference amplitude
    // is enforced exactly and held-out planes never affect selection.
    let error=0, reference=0;
    for (const p of fit) {
      const m=metrics(propagate(field,p.z_nm),p);
      error+=m.error;
      reference+=m.reference;
    }
    const residual=Math.sqrt(error/reference);
    if (!Number.isFinite(residual) || !Number.isFinite(reference))
      throw Error('unresolved fit or all positive-distance fit planes dark');
    history.push(residual);
    if (residual<bestError) {
      best=field;
      bestError=residual;
      bestIteration=step;
    }
    if (residual<=tolerance || step===max_iterations) break;

    for (const p of fit) {
      const predicted=propagate(field,p.z_nm);
      const target=project(predicted,p.intensity);
      const correction=map(target,([a,b],j,i)=>{
        const [x,y]=predicted[j][i];
        return [a-x,y-b];
      });
      // The angular spectrum kernel is even in transverse frequency.
      // P* d = conj(P conj(d)) also attenuates evanescent components.
      const adjoint=map(propagate(correction,p.z_nm),conj);
      field=map(field,([a,b],j,i)=>[a+adjoint[j][i][0],b+adjoint[j][i][1]]);
    }
    field=project(field,anchor.intensity);
  }

  // Fix the phase at the brightest reference pixel. Row-major tie break.
  const offset=Math.atan2(best[row][col][1],best[row][col][0]);
  const phase_rad=map(best,([x,y],j,i)=>{
    if (!anchor.intensity[j][i]) return null;
    const p=Math.atan2(y,x)-offset;
    return Math.atan2(Math.sin(p),Math.cos(p));
  });
  field=map(phase_rad,(p,j,i)=>pair(Math.sqrt(anchor.intensity[j][i]),p??0));
  const predictions=planes.map(p=>{
    const {error,reference,predicted}=metrics(p===anchor?field:propagate(field,p.z_nm),p);
    const relative_l2=reference?Math.sqrt(error/reference):null;
    if (relative_l2!==null && !Number.isFinite(relative_l2)) throw Error('unresolved plane error');
    return {z_nm:p.z_nm,role:p.role,intensity:predicted,rmse:Math.sqrt(error/(h*w)),relative_l2};
  });
  return {source,field,phase_rad,gauge_pixel_yx:[row,col],
    initialization:initial_phase_rad===undefined?'zero':'supplied',
    status:bestError<=tolerance?'fit_tolerance_met':'iteration_limit',
    iterations:history.length-1,best_iteration:bestIteration,fit_relative_l2:bestError,
    history,predictions};
};
