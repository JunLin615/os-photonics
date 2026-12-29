"use strict";

const filmports = require("./filmports.cjs");
const tau = 2 * Math.PI;
const c_nm_fs = 299.792458;
const abs2 = ([a,b]) => a*a + b*b;
const product = ([a,b],[u,v]) => [a*u-b*v, a*v+b*u];
const sum = xs => xs.reduce((a,b) => a+b, 0);
const positive = x => Number.isFinite(x) && x > 0;

module.exports = function pulse({stack, omega0_rad_fs, domega_rad_fs, amplitudes, spectral_moment, gates_fs}) {
  if (!stack || stack.incident !== undefined || stack.wavelength_nm !== undefined)
    throw Error("provide a film stack without incident waves or fixed wavelength");
  if (!positive(omega0_rad_fs) || !positive(domega_rad_fs) ||
      !Array.isArray(amplitudes) || amplitudes.length < 2 || amplitudes.length > 2048 ||
      !amplitudes.every(a => Array.isArray(a) && a.length === 2 && a.every(Number.isFinite)) ||
      !positive(sum(amplitudes.map(abs2))))
    throw Error("expected positive frequencies and 2 to 2048 finite complex bins of nonzero total energy");
  const n = amplitudes.length, center = Math.floor(n/2);
  const period_fs = tau / domega_rad_fs, dt_fs = period_fs/n;
  const period_s = period_fs * 1e-15;
  if (!positive(period_s/n)) throw Error("unresolved time grid");
  const time_fs = amplitudes.map((_,j) => (j-center)*dt_fs);
  const layer_J_m = (stack.layers || []).map(() => 0);
  let reference_planes_nm, previous = 0;
  const bins = amplitudes.map((a,k) => {
    const omega_rad_fs = omega0_rad_fs + (k-center)*domega_rad_fs;
    if (!Number.isFinite(omega_rad_fs) || omega_rad_fs <= previous)
      throw Error("grid must resolve distinct positive frequencies");
    previous = omega_rad_fs;
    const wavelength_nm = tau*c_nm_fs / omega_rad_fs;
    const port = filmports({...stack, wavelength_nm});
    reference_planes_nm = port.reference_planes_nm;
    // The filmports default excitation carries 1 W/m from the front.
    port.layer_W_m.forEach((loss,i) => { layer_J_m[i] += abs2(a)*loss; });
    return {omega_rad_fs, wavelength_nm, rear_angle_deg:port.rear_angle_deg,
      r:port.S[0][0], t:port.S[1][0]};
  });

  // Direct centered Fourier synthesis. Integer reduction keeps trig arguments small.
  function channel(spectrum) {
    const envelope = time_fs.map((_,j) => {
      let re = 0, im = 0;
      spectrum.forEach(([a,b],k) => {
        const phase = -tau * (((j-center)*(k-center)) % n) / n;
        const c = Math.cos(phase), s = Math.sin(phase);
        re += a*c-b*s;
        im += b*c+a*s;
      });
      return [re/Math.sqrt(period_s), im/Math.sqrt(period_s)];
    });
    const power_W_m = envelope.map(abs2);
    const energy_J_m = sum(spectrum.map(abs2));
    const integral = sum(power_W_m)*period_s/n;
    if (![energy_J_m, integral].every(Number.isFinite))
      throw Error("unresolved pulse energy or power");
    const peak = Math.max(...power_W_m);
    return {...(gates_fs===undefined?{}:{gates:require("./gates.cjs")(spectrum,period_fs,gates_fs)}),
      spectrum, envelope, power_W_m, energy_J_m,
      parseval_error_J_m:integral-energy_J_m,
      peak_time_fs:peak ? time_fs[power_W_m.indexOf(peak)] : null,
      boundary_energy_fraction:integral ?
        (power_W_m[0]+power_W_m[n-1])*period_s/n/integral : null};
  }

  const incident = channel(amplitudes);
  const reflected = channel(bins.map((b,k) => product(amplitudes[k],b.r)));
  const transmitted = channel(bins.map((b,k) => product(amplitudes[k],b.t)));
  const absorbed_J_m = sum(layer_J_m);
  const balance_error_J_m = incident.energy_J_m - reflected.energy_J_m -
                            transmitted.energy_J_m - absorbed_J_m;
  if (!Number.isFinite(balance_error_J_m)) throw Error("unresolved energy balance");
  let centroid;
  if(spectral_moment!==undefined){
    const {source,incident_gd_fs:gd,amplitude_floor=1e-14}=spectral_moment??{};
    if(typeof source!=="string"||!source.trim()||!Array.isArray(gd)||gd.length!==n||
       !gd.every(Number.isFinite)||!Number.isFinite(amplitude_floor)||amplitude_floor<0)
      throw Error("supply source and incident spectral phase derivative in fs for every bin");
    const envelopeSlope=spectral_moment.incident_log_amplitude_slope_fs;
    if(envelopeSlope!==undefined&&(!Array.isArray(envelopeSlope)||envelopeSlope.length!==n||
       !envelopeSlope.every(Number.isFinite)))
      throw Error("supply one incident log-amplitude slope per frequency in fs");
    const delay=require("./delay.cjs");
    const slopes=bins.map(({wavelength_nm})=>delay({...stack,wavelength_nm,method:"local",amplitude_floor}));
    const input_fs=sum(amplitudes.map((a,i)=>(abs2(a)/incident.energy_J_m)*gd[i]));
    if(!Number.isFinite(input_fs))throw Error("unresolved incident moment");
    function moment(out,key){
      const weights=out.spectrum.map(abs2);
      const unresolved=[];
      for(let i=0;i<n;i++)if(weights[i]>0&&slopes[i][key].status!=="local")
        unresolved.push({bin:i,reason:slopes[i][key].status});
      if(!out.energy_J_m||unresolved.length)
        return {status:unresolved.length?"unresolved":"dark",centroid_fs:null,unresolved};
      const mean=fn=>sum(weights.map((w,i)=>w>0?(w/out.energy_J_m)*fn(i):0));
      const propagation_fs=mean(i=>slopes[i][key].gd_fs);
      const filtered_input_fs=mean(i=>gd[i]);
      const centroid_fs=filtered_input_fs+propagation_fs;
      const shift_fs=centroid_fs-input_fs;
      if(![input_fs,propagation_fs,filtered_input_fs,centroid_fs,shift_fs].every(Number.isFinite))
        throw Error("unresolved spectral time moment");
      let duration;
      if(envelopeSlope!==undefined){
        if(weights.some((w,i)=>!w||!Number.isFinite(slopes[i][key].power_log_amplitude_slope_fs))){
          duration={status:"unresolved"};
        }else{
          const amplitude_fs2=mean(i=>(envelopeSlope[i]+slopes[i][key].power_log_amplitude_slope_fs)**2);
          const phase_fs2=mean(i=>(gd[i]+slopes[i][key].gd_fs-centroid_fs)**2);
          const rms_fs=Math.sqrt(amplitude_fs2+phase_fs2);
          const margin=period_fs/2-Math.abs(centroid_fs);
          duration=Number.isFinite(rms_fs)?{status:"quadrature",amplitude_fs2,phase_fs2,rms_fs,
            tail_estimate_cap:margin>0?Math.min(1,(rms_fs/margin)**2):1}:{status:"unresolved"};
        }
      }
      return {...(duration?{duration}:{}),status:"quadrature",centroid_fs,propagation_fs,filtered_input_fs,
        reshaping_fs:filtered_input_fs-input_fs,shift_fs,
        outside_period:Math.abs(centroid_fs)>=period_fs/2};
    }
    centroid={source,input_fs,reflected:moment(reflected,"r"),transmitted:moment(transmitted,"t")};
  }
  return {...(centroid?{centroid}:{}),period_fs, dt_fs, time_fs, bins, reference_planes_nm,
    incident, reflected, transmitted, layer_J_m, absorbed_J_m, balance_error_J_m};
};
