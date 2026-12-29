'use strict';

const positive=x=>Number.isFinite(x)&&x>0;
const pair=(p,check)=>Array.isArray(p)&&p.length===2&&p.every(check);
const array=(n,f)=>Array.from({length:n},(_,i)=>f(i));
const sum=rows=>rows.reduce((total,row)=>row.reduce((v,x)=>v+x,total),0);
const complete=f=>Math.abs(f-1)<=1e-12;

function axis(x) {
  if (!Array.isArray(x)||x.length<2||!x.every((v,i)=>
    Number.isFinite(v)&&(!i||positive(v-x[i-1])))) throw Error('expected increasing PSF axes');
}

// Weights of the two linear endpoint basis functions integrated over
// each intersected segment. No extrapolation beyond the given grid.
function segments(x,lo,hi) {
  const pieces=[];
  if (!(hi>lo)) throw Error('unresolved detector coordinates');
  for (let i=0;i<x.length-1;i++) {
    const a=Math.max(x[i],lo), b=Math.min(x[i+1],hi);
    if (!(b>a)) continue;
    const length=b-a;
    const t=((a-x[i])+length/2)/(x[i+1]-x[i]);
    pieces.push({i,length,t});
  }
  return pieces;
}

function integrate(values,X,Y) {
  let area=0,fraction=0;
  for (const {i:j,length:dy,t:v} of Y) for (const {i,length:dx,t:u} of X) {
    const a=values[j][i], b=values[j][i+1], c=values[j+1][i], d=values[j+1][i+1];
    if (a===null||b===null||c===null||d===null) continue;
    const lower=(1-u)*a+u*b, upper=(1-u)*c+u*d;
    area+=dx*dy;
    fraction+=((1-v)*lower+v*upper)*dx*dy;
  }
  if (![area,fraction].every(Number.isFinite)) throw Error('unresolved area or power');
  return {area,fraction};
}

function image({x_m:x,y_m:y,psf_per_m2:values},shape,center,pitch,active,power) {
  const [ny,nx]=shape;
  function bins(t,n,c,p,d) {
    const lo=c-n*p/2, hi=c+n*p/2;
    return {window:segments(t,t[0],t.at(-1)),fov:segments(t,lo,hi),
      pixels:array(n,i=>{
        const a=lo+i*p+(p-d)/2;
        return segments(t,a,a+d);
      })};
  }
  const X=bins(x,nx,center[0],pitch[0],active[0]);
  const Y=bins(y,ny,center[1],pitch[1],active[1]);
  const window=integrate(values,X.window,Y.window);
  const fov=integrate(values,X.fov,Y.fov);
  const pixelArea=active[0]*active[1], area=nx*ny*pitch[0]*pitch[1];
  if (![pixelArea,area].every(positive)) throw Error('unresolved area');
  const pixel_coverage=[],pixel_covered_W=[],pixel_W=[];
  for (const row of Y.pixels) {
    const cells=X.pixels.map(col=>integrate(values,col,row));
    const coverage=cells.map(c=>c.area/pixelArea);
    if (coverage.some(v=>!Number.isFinite(v)||v>1+1e-10)) throw Error('unresolved cell coverage');
    pixel_coverage.push(coverage);
    pixel_covered_W.push(cells.map(c=>c.fraction*power));
    pixel_W.push(cells.map((c,i)=>complete(coverage[i])?c.fraction*power:null));
  }
  const covered_active_W=sum(pixel_covered_W);
  const activeArea=nx*ny*pixelArea;
  const activeCovered=sum(pixel_coverage)*pixelArea;
  const gapArea=area-activeArea;
  const covered_fov_W=fov.fraction*power;
  const covered_gap_W=covered_fov_W-covered_active_W;
  const window_W=window.fraction*power;
  const covered_outside_fov_W=window_W-covered_fov_W;
  const remaining_W=power-window_W;
  const fov_coverage=fov.area/area, active_coverage=activeCovered/activeArea;
  const gapMissing=gapArea-(fov.area-activeCovered);
  const fullGap=Math.abs(gapMissing)<=1e-12*area;
  const fullActive=pixel_coverage.every(row=>row.every(complete));
  if (![covered_active_W,window_W,active_coverage,fov_coverage,remaining_W].every(Number.isFinite)||
      fov_coverage>1+1e-10) throw Error('unresolved detector integration');

  // Any unsampled power could be beyond the field. It can only be
  // assigned entirely outside when the complete field is covered.
  const overfull=window.fraction>1+1e-12;
  const unknown=Math.max(0,remaining_W);
  const outside_fov_bounds_W=overfull?null:
    [covered_outside_fov_W+(complete(fov_coverage)?unknown:0),covered_outside_fov_W+unknown];
  const active_bounds_W=overfull?null:[covered_active_W,covered_active_W+(fullActive?0:unknown)];
  return {status:overfull?'excess_integral':complete(fov_coverage)?'covered':'partial',
    pixel_W,pixel_covered_W,pixel_coverage,covered_active_W,covered_gap_W,
    active_W:fullActive?covered_active_W:null,gap_W:fullGap?covered_gap_W:null,
    covered_fov_W,covered_outside_fov_W,active_bounds_W,outside_fov_bounds_W,
    active_coverage,fov_coverage,uncovered_fov_m2:Math.max(0,area-fov.area),
    window_W,window_integral:window.fraction,remaining_W};
}

module.exports=function detector({source,psf,power_W,center_m,shape,pitch_m,active_m=pitch_m}) {
  if (typeof source!=='string'||!source.trim()||!Number.isFinite(power_W)||power_W<0||
      !pair(center_m,Number.isFinite)||!pair(shape,v=>Number.isSafeInteger(v)&&v>0)||
      !pair(pitch_m,positive)||!pair(active_m,positive)||active_m.some((v,i)=>v>pitch_m[i]))
    throw Error('invalid source, power or pixel geometry');
  const {x_m:x,y_m:y,psf_per_m2:values}=psf;
  axis(x); axis(y);
  if (!Array.isArray(values)||values.length!==y.length) throw Error('invalid PSF height');
  let missing=false;
  for (const row of values) {
    if (!Array.isArray(row)||row.length!==x.length) throw Error('invalid PSF width');
    for (const v of row) {
      if (v===null) missing=true;
      else if (!Number.isFinite(v)||v<0) throw Error('expected nonnegative intensity or null');
    }
  }
  const run=data=>image(data,shape,center_m,pitch_m,active_m,power_W);
  const result=run(psf);
  let coarsening=null;
  if (!missing&&(x.length>2||y.length>2)) {
    const keep=(_,i,a)=>i%2===0||i===a.length-1;
    const coarse=run({x_m:x.filter(keep),y_m:y.filter(keep),
      psf_per_m2:values.filter(keep).map(row=>row.filter(keep))});
    const delta=result.pixel_covered_W.map((row,j)=>row.map((v,i)=>
      Math.abs(v-coarse.pixel_covered_W[j][i])));
    coarsening={pixel_l1_W:sum(delta),window_difference_W:result.window_W-coarse.window_W,
      fov_difference_W:result.covered_fov_W-coarse.covered_fov_W};
  }
  return {source,power_W,shape,center_m,pitch_m,active_m,...result,
    diagnostics:{coarsening,missing_samples:missing,input_status:psf.status??null,
      input_undersampling:psf.diagnostics?.focal_undersampling??null}};
};
