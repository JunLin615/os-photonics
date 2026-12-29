"use strict";
const finite=require("./finite.cjs");
const pi=Math.PI,one=[1,0],zero=()=>[0,0];
const norm=([a,b])=>a*a+b*b;
const scale=([a,b],x)=>[x*a,x*b];
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const add=([a,b],[c,d])=>[a+c,b+d];
const sub=([a,b],[c,d])=>[a-c,b-d];
const conj=([a,b])=>[a,-b];
const div=(x,y)=>scale(mul(x,conj(y)),1/norm(y));
const phase=x=>[Math.cos(x),Math.sin(x)];
const positive=x=>Number.isFinite(x)&&x>0;
// Eight-point Gauss-Legendre on each of N panels.
function integrate(end,N,visit) {
  const half=end/(2*N);
  for (let j=0;j<N;j++) for (const [node,weight] of [
    [.1834346424956498,.362683783378362],
    [.525532409916329,.3137066458778873],
    [.7966664774136267,.2223810344533745],
    [.9602898564975363,.1012285362903763]]) {
    for (const sign of [-1,1]) visit(half*(2*j+1+sign*node),half*weight);
  }
}


// Interface at z=0, finite cells in z<0. w,v are longitudinal
// wave numbers in units of host k, Im >= 0 on both sides.
function interfaceKernel(input,m,gap,panels,beam) {
  return finite.background(input,({cells,k,step,nx,nz,tm,dim,angle_deg})=>{
    const U=Math.sqrt((m-1)*(m+1)),M=m*m;
    const height=k*gap+nz*step/2;
    if (height>12||!positive(step)) throw Error("require k times center height ≤ 12");
    const depth=cells.map(c=>height-c.z);
    const reflect=(w,v)=>div(sub(scale(w,tm?M:1),v),add(scale(w,tm?M:1),v));
    const s=Math.sin(angle_deg*pi/180),c=Math.cos(angle_deg*pi/180);
    const r=reflect([c,0],[Math.hypot(U,c),0]);
    const illumination=beam?beam(k,panels):[{s,c,r,A:one,W:1}]
    for(const node of illumination){
      node.v=Math.hypot(U,node.c)
      node.r=reflect([node.c,0],[node.v,0])
    }
    const drive=cells.flatMap((a,i)=>{
      const field=Array.from({length:dim},zero)
      for(const {s,c,r,A,W} of illumination){
        const inc=phase(s*a.x-c*depth[i]),back=mul(r,phase(s*a.x+c*depth[i]));
        const wave=tm?[scale(sub(inc,back),c),scale(add(inc,back),-s)]:[add(inc,back)];
        wave.forEach((v,j)=>field[j]=add(field[j],scale(mul(A,v),W)))
      }
      return field
    });
    // The Sommerfeld factor i dq/(4π w) becomes i dθ/(4π) on
    // the propagating branch and du/(4π q) for w = i u.
    const modes=[];
    function append(q,w,v,dqOverW,propagating,lowerWeight) {
      const reflection=reflect(w,v);
      const factor=scale(mul(propagating?[0,1]:one,reflection),dqOverW/(4*pi));
      for (const sign of [-1,1]) {
        const p=sign*q;
        const tensor=tm?[scale(mul(w,w),-1),scale(w,p),scale(w,-p),[p*p,0]]:[one];
        modes.push({p,w,v,reflection,propagating,lowerWeight,
          upperWeight:propagating?dqOverW:0,block:tensor.map(t=>mul(factor,t))});
      }
    }
    integrate(pi/2,panels,(t,W)=>{
      const w=Math.cos(t),v=Math.hypot(U,w);
      append(Math.sin(t),[w,0],[v,0],W,true,W*w/v);
    });
    if (U) {
      integrate(pi/2,panels,(t,W)=>{
        const u=U*Math.sin(t),v=U*Math.cos(t),q=Math.hypot(1,u);
        append(q,[0,u],[v,0],W*v/q,false,W*u/q);
      });
      // The remaining spectrum is evanescent in both half spaces.
      // Truncate after 44 more e-folds at the shallowest center pair.
      const end=Math.acosh(1+44/((2*k*gap+step)*U));
      integrate(end,4*panels,(t,W)=>{
        const u=U*Math.cosh(t),v=U*Math.sinh(t),q=Math.hypot(1,u);
        append(q,[0,u],[0,v],W*v/q,false,0);
      });
    }
    // Horizontal translation and the sum of the depths fix each block.
    const cache=new Map();
    function reflected(i,j) {
      if (!U) return null;
      const key=(Math.floor(i/nx)+Math.floor(j/nx))*2*nx+i%nx-j%nx;
      if (!cache.has(key)) {
        const dx=cells[i].x-cells[j].x,H=depth[i]+depth[j];
        const values=Array.from({length:dim*dim},zero);
        for (const {p,w,block} of modes) {
          const amp=scale(phase(p*dx+w[0]*H),Math.exp(-w[1]*H));
          for (let a=0;a<values.length;a++) values[a]=add(values[a],mul(amp,block[a]));
        }
        cache.set(key,values);
      }
      return cache.get(key);
    }
    function finish({field,sources,loss}) {
      const spectrum=[];
      let upper_nm=0,ordinary_nm=0,supercritical_nm=0;
      function radiation(p,w,v,reflection,propagating){
        let down=zero(),up=zero();
        cells.forEach((a,i)=>{
          const A=sources[i*dim],B=sources[i*dim+1];
          const toward=tm?sub(mul(w,A),scale(B,p)):A;
          const propagation=scale(phase(-p*a.x+w[0]*depth[i]),Math.exp(-w[1]*depth[i]));
          down=add(down,mul(toward,propagation));
          if (propagating) {
            const away=tm?scale(add(mul(w,A),scale(B,p)),-1):A;
            up=add(up,mul(away,phase(-p*a.x-w[0]*depth[i])));
          }
        });
        // Saddle-point Jacobian v/w times forward transmission.
        const transfer=div(scale(v,tm?2*m:2),add(v,scale(w,tm?M:1)));
        const lower=mul(transfer,down),upper=propagating?add(up,mul(reflection,down)):null;
        return {upper,lower,transfer}
      }
      for (const {p,w,v,reflection,propagating,upperWeight,lowerWeight} of modes) {
        if (!lowerWeight) continue;
        const {upper,lower}=radiation(p,w,v,reflection,propagating)
        const L=norm(lower)*lowerWeight/(8*pi*k);
        if (propagating) ordinary_nm+=L;
        else supercritical_nm+=L;
        if (upper) upper_nm+=norm(upper)*upperWeight/(8*pi*k);
        spectrum.push({kx_over_k:p,upper,lower,upper_weight_rad:upperWeight,
          lower_weight_rad:lowerWeight,supercritical:!propagating});
      }
      const lower_nm=ordinary_nm+supercritical_nm,scattering_nm=upper_nm+lower_nm;
      const extinction_nm=sources.reduce((a,b,i)=>a+mul(conj(drive[i]),b)[1],0)/k;
      const absorption_nm=loss.reduce((a,b)=>a+b,0);
      const grid=a=>Array.from({length:nz},(_,j)=>a.slice(j*nx,(j+1)*nx));
      const components=tm?{Ex:grid(field.filter((v,i)=>!(i%2))),Ez:grid(field.filter((v,i)=>i%2))}:
        {Ey:grid(field)};
      if(beam){
        const factor=k/(2*pi)
        const upper={background:0,scattered:upper_nm*factor,interference:0}
        const lower={background:0,scattered:lower_nm*factor,interference:0}
        for(const {s,c,r,v,A,W} of illumination){
          const out=radiation(s,[c,0],[v,0],r,true)
          for(const [side,F,D,weight] of [[upper,out.upper,r,W],[lower,out.lower,out.transfer,W*c/v]]){
            const direct=mul(A,D)
            side.background+=weight*norm(direct)
            side.interference-=weight*mul(conj(direct),F)[1]/(2*pi)
          }
        }
        for(const side of [upper,lower])side.total=side.background+side.scattered+side.interference
        const absorbed=absorption_nm*factor
        return {field,upper,lower,absorbed,extinction:extinction_nm*factor,
          supercritical:supercritical_nm*factor,center_z_nm:-height/k,
          cells:grid(loss.map(v=>v*factor)),balance:1-upper.total-lower.total-absorbed}
      }
      return {field,...components,spectrum,upper_nm,ordinary_nm,supercritical_nm,lower_nm,scattering_nm,
        extinction_nm,absorption_nm,cell_absorption_nm:grid(loss),
        balance_error_nm:extinction_nm-absorption_nm-scattering_nm,
        center_z_nm:-height/k,reflection:r,self_reflected:reflected(cells.length-1,cells.length-1)};
    }
    return {drive,reflected,finish};
  });
}

module.exports=function substrate2d(input) {
  const {background_n:host=1,substrate_n:glass,gap_nm:gap,angle_deg=0,
    panels=6,rtol=1e-5}=input;
  if (!positive(glass)||glass<host||glass>4*host||!Number.isFinite(gap)||gap<0||
      !Number.isFinite(angle_deg)||Math.abs(angle_deg)>=90||!Number.isInteger(panels)||
      panels<1||panels>48||!positive(rtol)||rtol>=1)
    throw Error("require 1 ≤ substrate/host ≤ 4, nonnegative gap and forward incidence");
  const m=glass/host;
  const coarse=interfaceKernel(input,m,gap,panels);
  const {field,...fine}=interfaceKernel(input,m,gap,2*panels);
  const change={};
  for (const key of ["upper_nm","ordinary_nm","supercritical_nm","extinction_nm","absorption_nm"])
    change[key]=fine[key]-coarse[key];
  const power_scale=Math.max(fine.scattering_nm+fine.absorption_nm,
    Math.abs(fine.extinction_nm),Number.MIN_VALUE);
  const power_relative=Math.max(Math.abs(fine.balance_error_nm),
    ...Object.values(change).map(Math.abs))/power_scale;
  const field_change=Math.max(...field.map((v,i)=>Math.hypot(...sub(v,coarse.field[i]))));
  const metric=Math.max(power_relative,field_change);
  if (!Number.isFinite(metric)) throw Error("nonfinite substrate response");
  return {...fine,status:metric<=rtol?"computed":"unresolved",
    diagnostics:{panels:2*panels,change,power_relative,field_change,metric,rtol}};
};

module.exports.focus=(input,panels,beam)=>{
  const m=input.substrate_n/(input.background_n??1),gap=input.gap_nm
  if(!(m>=1&&m<=4&&positive(input.substrate_n)&&Number.isFinite(gap)&&gap>=0))
    throw Error("Require substrate ratio 1..4 and nonnegative gap")
  return interfaceKernel(input,m,gap,panels,beam)
}
module.exports.integrate=integrate
