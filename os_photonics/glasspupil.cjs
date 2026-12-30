"use strict";
// Uniform Jones vector per unit solid angle in the incident glass.
const pi=Math.PI;
const mul=([x,y],[u,v])=>[x*u-y*v,x*v+y*u];
const add=([x,y],[u,v])=>[x+u,y+v];
const scale=([x,y],a)=>[x*a,y*a];
const ratio=(t,x,y)=>scale([x,-y],t/(x*x+y*y));
const norm=a=>Math.hypot(...a.flat());
const nodes=require("./voxeliter.cjs").quadrature;

function prepare(input) {
  const {glass_pupil:p,substrate_n:g,wavelength_nm:l}=input;
  if(!p||input.angle_deg!==undefined||input.incident_azimuth_deg!==undefined||
     input.incident_side!==undefined||input.direction!==undefined||
     typeof p.source!=="string"||!p.source.trim()||!(p.power_W>0&&Number.isFinite(p.power_W)))
    throw Error("glass pupil requires power and provenance without plane-wave settings");
  const reference=p.power_W/(l*1e-9/g)**2;
  if(!(reference>0&&Number.isFinite(reference))) throw Error("unresolved pupil power");
  const receive=input.collection?.receive;
  if(input.heat!==undefined||receive?.irradiance_W_m2!==undefined)
    throw Error("glass pupil supplies the heat and port irradiance scale");
  return {...input,incident_side:"substrate",heat:{source:p.source,irradiance_W_m2:reference},
    ...(receive?{collection:{...input.collection,receive:{...receive,irradiance_W_m2:reference}}}:{})};
}

function focus(input,jones,k,m) {
  const {source,power_W,na,inner_na=0,origin_xy_nm=[0,0],radial=10,azimuth=16}=input.glass_pupil;
  const index=input.substrate_n;
  if(!(Number.isFinite(na)&&Number.isFinite(inner_na)&&0<=inner_na&&inner_na<na&&na<=index)||
      !Array.isArray(origin_xy_nm)||origin_xy_nm.length!==2||!origin_xy_nm.every(Number.isFinite)||
      !Number.isInteger(radial)||radial<4||radial>32||!Number.isInteger(azimuth)||azimuth<6||azimuth>48)
    throw Error("invalid glass annulus, reference point or quadrature");
  const mu=n=>Math.sqrt((index-n)*(index+n))/index;
  const low=mu(na),high=mu(inner_na),critical=Math.sqrt((m-1)*(m+1))/m;
  const omega=2*pi*(high-low);
  if(!(omega>1e-10)) throw Error("unresolved solid angle");
  const diagnostics={incident_side:"substrate",source,power_W,solid_angle_sr:omega,
    reference_W_m2:input.heat.irradiance_W_m2,origin_xy_nm,na,inner_na,
    radial:2*radial,azimuth:2*azimuth,supercritical_fraction:Math.max(0,Math.min(1,(critical-low)/(high-low))),
    radial_change:0,azimuth_change:0};

  function grid(n,count,shift) {
    const angles=Array.from({length:count},(_,j)=>{
      const phi=2*pi*(j+shift)/count,a=Math.cos(phi),b=Math.sin(phi);
      return {a,b,p:add(scale(jones[0],a),scale(jones[1],b)),
        s:add(scale(jones[1],a),scale(jones[0],-b))};
    });
    const rows=[];
    for(const sign of [-1,1]) {
      const l=Math.sqrt(Math.max(0,sign*((sign>0?low:high)-critical)));
      const h=Math.sqrt(Math.max(0,sign*((sign>0?high:low)-critical)));
      if(h===l) continue;
      for(const {mu:u,weight} of nodes(n)) {
        const t=(l+h+(h-l)*u)/2,c=critical+sign*t*t,V=m*c;
        const q=m*Math.sqrt(Math.max(0,(1-c)*(1+c)));
        const z=m*t*Math.sqrt(c+critical),wr=sign>0?z:0,wi=sign<0?z:0;
        const ts=ratio(2*V,V+wr,wi),tp=ratio(2*m*V,V+m*m*wr,m*m*wi);
        const density=weight*(h-l)*t*2*pi/count/Math.sqrt(m*omega);
        const waves=angles.map(({a,b,s,p})=>{
          const S=mul(ts,s),P=mul(tp,p),D=mul([wr,wi],P);
          return {a,b,s,p,S,P,field:[add(scale(D,a),scale(S,-b)),add(scale(D,b),scale(S,a)),scale(P,-q)]};
        });
        rows.push({waves,q,wr,wi,density,V,ts,tp});
      }
    }
    const sample=([x,y,z])=>{
      const X=k*(x-origin_xy_nm[0]),Y=k*(y-origin_xy_nm[1]),Z=k*z;
      if(!(Math.hypot(X,Y)*na/(input.background_n??1)<32)) throw Error("excessive pupil phase span");
      const field=[[0,0],[0,0],[0,0]];
      for(const row of rows) {
        const f=row.density*Math.exp(-Z*row.wi);
        for(const wave of row.waves) {
          const phase=row.q*(X*wave.a+Y*wave.b)+Z*row.wr;
          const re=f*Math.cos(phase),im=f*Math.sin(phase);
          for(let j=0;j<3;j++) {
            const [a,b]=wave.field[j];
            field[j][0]+=re*a-im*b;
            field[j][1]+=re*b+im*a;
          }
        }
      }
      return field;
    };
    // Integrate the two outgoing cross terms against empty-interface
    // amplitudes in glass solid angle. Only the incident pupil overlaps.
    sample.cross=(spectrum,[x,y])=>{
      const X=k*(origin_xy_nm[0]-x),Y=k*(origin_xy_nm[1]-y);
      let R=0,T=0,lower=0,upper=0;
      const abs2=([u,v])=>u*u+v*v;
      const overlap=(ref,out)=>ref[1]*out[0]-ref[0]*out[1];
      for(const {waves,q,wr,wi,density,V,ts,tp} of rows) {
        const rs=add(ts,[-1,0]),rp=add([1,0],scale(tp,-1/m));
        const W=[wr,wi];
        for(const {a,b,s,p,S,P} of waves) {
          const phi=q*(X*a+Y*b),shift=[Math.cos(phi),Math.sin(phi)];
          const beam=spectrum(W,q,a,b,wr>0);
          const weight=density*Math.sqrt(m/omega);
          const reflectedS=mul(rs,s),reflectedP=mul(rp,p);
          R+=weight*(abs2(reflectedS)+abs2(reflectedP));
          T+=weight*(wr/V)*(abs2(S)+abs2(P));
          const scaleFlux=2*(k**3*m/(2*pi))*m*density;
          lower+=scaleFlux*(overlap(reflectedS,mul(shift,mul(ts,beam.S)))+
                            overlap(reflectedP,mul(shift,mul(tp,beam.P))));
          if(wr>0) {
            const outS=add(beam.Su,scale(mul(rs,beam.S),-1));
            const outP=scale(add(beam.Pu,mul(rp,beam.P)),-1);
            upper+=scaleFlux*(overlap(S,mul(shift,outS))+overlap(P,mul(shift,outP)));
          }
        }
      }
      return {R,T,lower,upper};
    };
    return sample;
  }
  const full=grid(2*radial,2*azimuth,.5),r=grid(radial,2*azimuth,.5),a=grid(2*radial,azimuth,.125);
  const cache=new Map();
  function drive(site) {
    const key=site.join(",");
    if(!cache.has(key)) {
      const E=full(site);
      const change=f=>norm(f(site).map((v,i)=>add(v,scale(E[i],-1))))/Math.sqrt(omega);
      diagnostics.radial_change=Math.max(diagnostics.radial_change,change(r));
      diagnostics.azimuth_change=Math.max(diagnostics.azimuth_change,change(a));
      cache.set(key,E);
    }
    return cache.get(key);
  }
  function flux(spectrum,site,powers,absorption_nm2,work_nm2) {
    const base=full.cross(spectrum,site);
    const {R,T,lower,upper}=base;
    const change=f=>{
      const row=f.cross(spectrum,site);
      return power_W*Math.max(...Object.keys(row).map(key=>Math.abs(row[key]-base[key])));
    };
    const area=(k*m/(2*pi))**2;
    const reflected_W=power_W*(R+lower+area*(powers.ordinary_nm2+powers.supercritical_nm2));
    const transmitted_W=power_W*(T+upper+area*powers.upper_nm2);
    const absorbed_W=power_W*area*absorption_nm2;
    const output={reflected_W,transmitted_W,absorbed_W,empty_reflected_W:power_W*R,
      empty_transmitted_W:power_W*T,reflected_cross_W:power_W*lower,transmitted_cross_W:power_W*upper,
      radial_change_W:change(r),azimuth_change_W:change(a),
      empty_balance_W:power_W*(1-R-T),interference_error_W:power_W*(lower+upper+area*work_nm2),
      balance_error_W:power_W-reflected_W-transmitted_W-absorbed_W};
    if(!Object.values(output).every(Number.isFinite)) throw Error("nonfinite glass flux");
    return output;
  }
  return {drive,diagnostics,flux};
}
module.exports={prepare,focus};
