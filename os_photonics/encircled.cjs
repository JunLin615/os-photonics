'use strict';

// Positive nodes and weights of Gauss-Legendre rules on [-1,1].
const G4=[[0.3399810435848563,0.6521451548625461],[0.8611363115940526,0.3478548451374538]];
const G8=[[0.1834346424956498,0.3626837833783620],[0.5255324099163290,0.3137066458778873],
  [0.7966664774136267,0.2223810344533745],[0.9602898564975363,0.1012285362903763]];

function validateAxis(axis) {
  if (!Array.isArray(axis)||axis.length<2||
      !axis.every((x,i)=>Number.isFinite(x)&&(!i||x>axis[i-1])))
    throw Error('expected increasing PSF coordinates');
}

function cells(psf,center) {
  const {x_m:x,y_m:y,psf_per_m2:z}=psf;
  validateAxis(x);
  validateAxis(y);
  if (!Array.isArray(z)||z.length!==y.length) throw Error('invalid PSF height');
  for (const row of z) {
    if (!Array.isArray(row)||row.length!==x.length||
        !row.every(v=>v===null||(Number.isFinite(v)&&v>=0))) throw Error('invalid PSF row');
  }
  const list=[];
  let window=0,missing=0;
  for (let j=1;j<y.length;j++) for (let i=1;i<x.length;i++) {
    const a=x[i-1]-center[0], b=x[i]-center[0], c=y[j-1]-center[1], d=y[j]-center[1];
    const area=(b-a)*(d-c);
    if (!(Number.isFinite(area)&&area>0)) throw Error('unresolved PSF cell');
    const values=[z[j-1][i-1],z[j-1][i],z[j][i-1],z[j][i]];
    const valid=!values.includes(null);
    const energy=valid?area*values.reduce((s,v)=>s+v/4,0):0;
    if (valid) window+=energy;
    else missing+=area;
    const min=Math.hypot(Math.max(0,a,-b),Math.max(0,c,-d));
    const max=Math.hypot(Math.max(Math.abs(a),Math.abs(b)),Math.max(Math.abs(c),Math.abs(d)));
    list.push({a,b,c,d,values,valid,area,energy,min,max});
  }
  if (![window,missing].every(Number.isFinite)) throw Error('unresolved window');
  return {list,window,missing};
}

function clipped(cell,r,rule) {
  const {a,b,c,d,values:[ll,lr,ul,ur],valid}=cell;
  // Split at every transition between a horizontal edge and the circle.
  // x=r sin(t) removes the square-root slope singularity at the rim.
  const left=Math.max(-r,a), right=Math.min(r,b);
  const cuts=[left,right];
  if (left<0&&right>0) cuts.push(0);
  for (const y of [c,d]) if (Math.abs(y)<r) {
    const x=Math.sqrt((r-y)*(r+y));
    for (const v of [x,-x]) if (left<v&&v<right) cuts.push(v);
  }
  cuts.sort((u,v)=>u-v);
  let area=0,energy=0;
  for (let j=1;j<cuts.length;j++) {
    const start=Math.asin(cuts[j-1]/r), end=Math.asin(cuts[j]/r);
    const mid=(start+end)/2, half=(end-start)/2;
    if (!half) continue;
    for (const [node,weight] of rule) for (const sign of [-1,1]) {
      const t=mid+half*sign*node, x=r*Math.sin(t), bound=r*Math.cos(t);
      const lo=Math.max(-bound,c), hi=Math.min(bound,d);
      if (hi<=lo) continue;
      const da=weight*half*bound*(hi-lo);
      area+=da;
      // A vertical line through the bilinear interpolant is linear.
      if (valid) {
        const u=(x-a)/(b-a), v=(lo+(hi-lo)/2-c)/(d-c);
        energy+=da*((1-v)*((1-u)*ll+u*lr)+v*((1-u)*ul+u*ur));
      }
    }
  }
  return {area,energy};
}

module.exports=function encircled({source,psf,center_m,radii_m,power_W}) {
  if (typeof source!=='string'||!source.trim()||!Array.isArray(center_m)||
      center_m.length!==2||!center_m.every(Number.isFinite)||
      !Array.isArray(radii_m)||!radii_m.length||
      !radii_m.every((r,i)=>Number.isFinite(r)&&r>=0&&(!i||r>radii_m[i-1]))||
      (power_W!==undefined&&(!Number.isFinite(power_W)||power_W<0)))
    throw Error('expected source, center, increasing nonnegative radii and optional incident watts');
  const {list,window,missing}=cells(psf,center_m);
  const remainder=1-window, excess=remainder < -1e-12;
  const samples=radii_m.map(radius_m=>{
    const disk=Math.PI*radius_m**2;
    if (!Number.isFinite(disk)||(radius_m>0&&!disk)) throw Error('unresolved radius');
    let energy=0,covered=0,hole=0,change=0,areaChange=0;
    for (const cell of list) {
      if (radius_m<=cell.min) continue;
      let part=cell;
      if (radius_m<cell.max) {
        part=clipped(cell,radius_m,G8);
        const coarse=clipped(cell,radius_m,G4);
        change+=Math.abs(part.energy-coarse.energy);
        areaChange+=Math.abs(part.area-coarse.area);
      }
      if (cell.valid) { energy+=part.energy; covered+=part.area; }
      else hole+=part.area;
    }
    const inside=radius_m<=Math.min(center_m[0]-psf.x_m[0],psf.x_m.at(-1)-center_m[0],
      center_m[1]-psf.y_m[0],psf.y_m.at(-1)-center_m[1]);
    const complete=!disk||(hole===0&&inside);
    const outside=inside?0:Math.max(0,disk-covered-hole);
    const coverage=disk?(complete?1:Math.min(1,covered/disk)):null;
    const upper=energy+(complete?0:Math.max(0,remainder));
    const fraction_bounds=excess?null:[energy,upper];
    if (![energy,covered,hole,change,areaChange,upper].every(Number.isFinite))
      throw Error('unresolved circle integral');
    const result={radius_m,covered_fraction:energy,coverage,covered_area_m2:covered,
      missing_area_m2:hole,outside_window_m2:outside,complete,fraction_bounds,
      quadrature_difference:change,area_difference_m2:areaChange};
    if (power_W!==undefined) {
      result.covered_W=power_W*energy;
      result.power_bounds_W=fraction_bounds?.map(v=>v*power_W)??null;
      if (!Number.isFinite(result.covered_W)||!Number.isFinite(power_W*upper))
        throw Error('unresolved encircled power');
    }
    return result;
  });
  return {source,center_m,samples,window_integral:window,remaining_fraction:remainder,
    window_missing_m2:missing,status:excess?'excess_integral':samples.every(s=>s.complete)?'covered':'partial',
    diagnostics:{input_status:psf.status??null,input_undersampling:psf.diagnostics?.focal_undersampling??null,
      supplied_window_difference:Number.isFinite(psf.window_fraction)?window-psf.window_fraction:null}};
};
