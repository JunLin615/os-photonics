'use strict';

const waves = require('./waves.cjs');
const focus = require('./focus.cjs');
const zeros = n => Array.from({length:n},()=>0);
const matrix = n => Array.from({length:n},()=>Array.from({length:n},()=>[0,0]));
const finite = x => {
  if (!Number.isFinite(x)) throw Error('unresolved ensemble result');
  return x;
};

function accumulate(csd,a,b,weight) {
  for (let i=0;i<a.length;i++) {
    const [x,y]=a[i];
    for (let j=0;j<b.length;j++) {
      const [u,v]=b[j];
      // W_ij(a,b) = < E_i(a) conj(E_j(b)) >.
      csd[i][j][0]=finite(csd[i][j][0] + weight*(x*u+y*v));
      csd[i][j][1]=finite(csd[i][j][1] + weight*(y*u-x*v));
    }
  }
}

function summarize({a,b,csd},intensity) {
  const trace=[0,1].map(j=>finite(csd.reduce((sum,row,i)=>sum+row[i][j],0)));
  const ia=intensity[a], ib=intensity[b];
  const norm=Math.sqrt(ia)*Math.sqrt(ib), sum=finite(ia+ib);
  const mu=norm ? trace.map(v=>finite(v/norm)) : null;
  // Scan the phase alpha of the second field in E(a)+exp(i alpha) E(b).
  const contrast=2*Math.hypot(...trace);
  return {a,b,csd,trace,mu,visibility:sum?finite(contrast/sum):null,
    min_intensity:finite(sum-contrast),max_intensity:finite(sum+contrast)};
}

module.exports = function coherence({method,modes,pairs=[],...geometry}) {
  const focusing=method==='focus';
  if (!focusing && method!=='waves' && method!=='screens') throw Error('expected waves, screens or focus');
  const propagate=method==='screens'?require('./screens.cjs'):waves;
  if (!Array.isArray(modes) || modes.length===0 || !Array.isArray(pairs))
    throw Error('nonempty modes and pair array required');
  if (['field','ex','ey'].some(key=>key in geometry))
    throw Error('supply fields inside modes');
  const scalar=modes[0]?.field!==undefined;
  if (scalar && focusing) throw Error('focus requires vector modes');
  const components=scalar?1:3;
  let intensity, shape, correlations, flux, width, height, pupilPower=0;
  const diagnostics=[];
  for (const {weight,field,ex,ey,...other} of modes) {
    if (Object.keys(other).length) throw Error('only weight and field components belong in modes');
    if (!Number.isFinite(weight) || weight<0) throw Error('nonnegative finite weights required');
    if (scalar ? field===undefined || ex!==undefined || ey!==undefined :
        field!==undefined || ex===undefined || ey===undefined)
      throw Error('inconsistent scalar or vector modes');
    const grid=scalar?field:ex;
    if (intensity && (height!==grid.length || width!==grid[0]?.length))
      throw Error('inconsistent pupil grids');
    const result=focusing ? focus({...geometry,ex,ey}) :
      propagate({...geometry,field,ex,ey});
    if (!intensity) {
      height=grid.length;
      width=grid[0].length;
      shape=focusing?[result.samples.length]:[height,width];
      const count=focusing?shape[0]:height*width;
      intensity=zeros(count);
      if (focusing) flux=Array.from({length:count},()=>zeros(3));
      correlations=pairs.map(pair=>{
        if (!Array.isArray(pair) || pair.length!==2 ||
            !pair.every(v=>Number.isInteger(v) && v>=0 && v<count))
          throw Error('expected pairs of zero-based sample indices');
        return {a:pair[0],b:pair[1],csd:matrix(components)};
      });
    }
    diagnostics.push(result.diagnostics);
    const at=i=>{
      if (focusing) return result.samples[i].e_v_m;
      const y=Math.floor(i/width), x=i%width;
      return scalar?[result.field[y][x]]:[result.ex[y][x],result.ey[y][x],result.ez[y][x]];
    };
    for (let i=0;i<intensity.length;i++) {
      const e=at(i);
      intensity[i]=finite(intensity[i]+weight*e.reduce((sum,[x,y])=>sum+x*x+y*y,0));
      if (focusing) result.samples[i].poynting_w_m2.forEach((p,j)=>{
        flux[i][j]=finite(flux[i][j]+weight*p);
      });
    }
    for (const {a,b,csd} of correlations) accumulate(csd,at(a),at(b),weight);
    if (focusing) pupilPower=finite(pupilPower+weight*result.pupil_power_w);
  }
  return {shape,components,intensity,pairs:correlations.map(p=>summarize(p,intensity)),
    diagnostics,...(focusing?{poynting_w_m2:flux,pupil_power_w:pupilPower}:{})};
};
