"use strict";

const kernels = {
  phaseface: () => require("./phaseface.cjs"),
  modeexposure: () => require("./modeexposure.cjs"),
  portmesh: () => require("./portmesh.cjs"),
  crossedgap: () => require("./crossedgap.cjs"),
  cubereceiver: () => require("./cubereceiver.cjs"),
  array_patch: () => require("./array_patch.cjs"),
  cubewave: () => require("./cubewave.cjs"),
  crossedports: () => require("./crossedports.cjs"),
  portplane: () => require("./portplane.cjs"),
  portgauge: () => require("./portgauge.cjs"),
  porttrack: () => require("./porttrack.cjs"),
  fiberbounds: () => require("./fiberbounds.cjs"),
  fringes: () => require("./fringes.cjs"),
  fiberspectrum: () => require("./fiberspectrum.cjs"),
  crossedlines: () => require("./crossedlines.cjs"),
  piston: () => require("./piston.cjs"),
  fiberbeat: () => require("./fiberbeat.cjs"),
  fiberband: () => require("./fiberband.cjs"),
  jonesfit: () => require("./jonesfit.cjs"),
  spectralbalance: () => require("./spectralbalance.cjs"),
  slitbound: () => require("./slitbound.cjs"),
  fiberhigher: () => require("./fiberhigher.cjs"),
  subvoxel: () => require("./subvoxel.cjs"),
  fiberport: () => require("./fiberport.cjs"),
  submie: () => require("./submie.cjs"),
  fiberhe: () => require("./fiberhe.cjs"),
  phasefit: () => require("./phasefit.cjs"),
  rectscan: () => require("./rectscan.cjs"),
  bandwindows: () => require("./bandwindows.cjs"),
  linepowers: () => require("./linepowers.cjs"),
  angularpair: () => require("./angularpair.cjs"),
  criticalbeam: () => require("./criticalbeam.cjs"),
  walkoff: () => require("./walkoff.cjs"),
  subcylinder: () => require("./subcylinder.cjs"),
  rectband: () => require("./rectband.cjs"),
  striplimit: () => require("./striplimit.cjs"),
  lineref: () => require("./lineref.cjs"),
  rectphase: () => require("./rectphase.cjs"),
  thermalloop: () => require("./thermalloop.cjs"),
  uniformity: () => require("./uniformity.cjs"),
  pairband: () => require("./pairband.cjs"),
  subfocus: () => require("./subfocus.cjs"),
  rectbound: () => require("./rectbound.cjs"),
  substrate2d: () => require("./substrate2d.cjs"),
  rayleighband: () => require("./rayleighband.cjs"),
  pupilmix: () => require("./pupilmix.cjs"),
  physicalfit: () => require("./physicalfit.cjs"),
  crystalports: () => require("./crystalports.cjs"),
  dwellcover: () => require("./dwellcover.cjs"),
  growthcover: () => require("./growthcover.cjs"),
  growth: () => require("./growth.cjs"),
  pairtemp: () => require("./pairtemp.cjs"),
  crossing: () => require("./crossing.cjs"),
  deposition: () => require("./deposition.cjs"),
  rectopen: () => require("./rectopen.cjs"),
  dimer: () => require("./dimer.cjs"),
  stack_modes: () => require("./stack_modes.cjs").solve,
  processcover: () => require("./processcover.cjs"),
  marginbound: () => require("./marginbound.cjs"),
  crystalheat: () => require("./crystalheat.cjs"),
  rectpupil: () => require("./rectpupil.cjs"),
  crossedbeat: () => require("./crossedbeat.cjs"),
  crossed: () => require("./crossed.cjs"),
  spheroid: () => require("./spheroid.cjs"),
  feasible: () => require("./feasible.cjs"),
  interfaceimage: () => require("./interfaceimage.cjs"),
  rectfacet: () => require("./rectfacet.cjs"),
  interfacebody: () => require("./interfacebody.cjs"),
  rectvector: () => require("./rectvector.cjs"),
  conical: () => require("./conical.cjs"),
  miefocus: () => require("./miefocus.cjs"),
  voxfocus: () => require("./voxfocus.cjs"),
  slabcircuit: () => require("./slabcircuit.cjs"),
  ellipsoid: () => require("./ellipsoid.cjs"),
  shellphase: () => require("./shellphase.cjs"),
  harmonic: () => require("./harmonic.cjs"),
  slabopen: () => require("./slabopen.cjs"),
  ordertable: () => require("./ordertable.cjs"),
  linefocus: () => require("./linefocus.cjs"),
  guideopen: () => require("./guideopen.cjs"),
  shellimage: () => require("./shellimage.cjs"),
  shellgrid: () => require("./shellgrid.cjs"),
  strips: () => require("./strips.cjs"),
  guidegdd: () => require("./guidegdd.cjs"),
  oscfit: () => require("./oscfit.cjs"),
  coatedsphere: () => require("./coatedsphere.cjs"),
  fibertol: () => require("./fibertol.cjs"),
  jonestable: () => require("./jonestable.cjs"),
  intermix: () => require("./intermix.cjs"),
  guideheat: () => require("./guideheat.cjs"),
  pixelcal: () => require("./pixelcal.cjs"),
  etalon: () => require("./etalon.cjs"),
  vectortrack: () => require("./vectortrack.cjs"),
  interferogram: () => require("./interferogram.cjs"),
  crystalfocus: () => require("./crystalfocus.cjs"),
  vectorlaunch: () => require("./vectorlaunch.cjs"),
  scatterimage: () => require("./scatterimage.cjs"),
  refine: () => require("./refine.cjs"),
  polarpulse: () => require("./polarpulse.cjs"),
  vectorchannel: () => require("./vectorchannel.cjs"),
  bandbound: () => require("./bandbound.cjs"),
  polefit: () => require("./polefit.cjs"),
  pmd: () => require("./pmd.cjs"),
  anglebound: () => require("./anglebound.cjs"),
  polarchain: () => require("./polarchain.cjs"),
  guidebox: () => require("./guidebox.cjs"),
  jointfit: () => require("./jointfit.cjs"),
  guide2ds: () => require("./guide2ds.cjs"),
  twobeam: () => require("./twobeam.cjs"),
  vectororders: () => require("./vectororders.cjs"),
  guide2d: () => require("./guide2d.cjs"),
  modalport: () => require("./modalport.cjs"),
  open2d: () => require("./open2d.cjs"),
  cylinder: () => require("./cylinder.cjs"),
  fdfdmode: () => require("./fdfdmode.cjs"),
  polychromatic: () => require("./polychromatic.cjs"),
  circuit: () => require("./circuit.cjs"),
  yee2d: () => require("./yee2d.cjs"),
  channelcheck: () => require("./channelcheck.cjs"),
  mueller: () => require("./mueller.cjs"),
  recipe: () => require("./recipe.cjs"),
  polarimetry: () => require("./polarimetry.cjs"),
  yee: () => require("./yee.cjs"),
  bend: () => require("./bend.cjs"),
  pulse: () => require("./pulse.cjs"),
  fiberlaunch: () => require("./fiberlaunch.cjs"),
  orderbeam: () => require("./orderbeam.cjs"),
  solidangle: () => require("./solidangle.cjs"),
  polarpsf: () => require("./polarpsf.cjs"),
  fiber: () => require("./fiber.cjs"),
  encircled: () => require("./encircled.cjs"),
  volumegrid: () => require("./volumegrid.cjs"),
  voxeliter: () => require("./voxeliter.cjs"),
  coatedpupil: () => require("./coatedpupil.cjs"),
  portdelay: () => require("./portdelay.cjs"),
  voxelheat: () => require("./voxelheat.cjs"),
  portfit: () => require("./portfit.cjs"),
  detector: () => require("./detector.cjs"),
  spectralports: () => require("./spectralports.cjs"),
  otf: () => require("./otf.cjs"),
  spherecheck: () => require("./spherecheck.cjs"),
  portdata: () => require("./portdata.cjs"),
  aslab: () => require("./aslab.cjs"),
  psf: () => require("./psf.cjs"),
  stackcheck: () => require("./stackcheck.cjs"),
  launch: () => require("./launch.cjs"),
  zernike: () => require("./zernike.cjs"),
  ring: () => require("./ring.cjs"),
  ellipsometry: () => require("./ellipsometry.cjs"),
  filmports: () => require("./filmports.cjs"),
  inverse: () => require("./inverse.cjs"),
  radiation: () => require("./radiation.cjs"),
  cone: () => require("./cone.cjs"),
  facet: () => require("./facet.cjs"),
  wavefront: () => require("./wavefront.cjs"),
  lattice: () => require("./lattice.cjs"),
  collect: () => require("./collect.cjs"),
  bragg: () => require("./bragg.cjs"),
  retrieval: () => require("./retrieval.cjs"),
  nearfield: () => require("./nearfield.cjs"),
  taper: () => require("./taper.cjs"),
  network: () => require("./network.cjs"),
  voxel: () => require("./voxel.cjs"),
  pupilheat: () => require("./pupilheat.cjs"),
  profile: () => require("./profile.cjs"),
  radialsphere: () => require("./radialSphere.cjs"),
  mie: () => require("./mie.cjs"),
  pupil: () => require("./pupil.cjs"),
  coupler: () => require("./coupler.cjs"),
  materials: () => require("./materials.cjs"),
  dipoles: () => require("./dipoles.cjs"),
  coherence: () => require("./coherence.cjs"),
  coupling: () => require("./coupling.cjs"),
  design: () => require("./design.cjs"),
  focus: () => require("./focus.cjs"),
  convergence: () => require("./convergence.cjs"),
  channel: () => require("./channel.cjs"),
  stokes: () => require("./stokes.cjs"),
  tm: () => require("./tm.cjs"),
  multiport: () => require("./multiport.cjs"),
  oblique: () => require("./oblique.cjs").direct,
  cellheat: () => require("./cellheat.cjs"),
  farfield: () => require("./farfield.cjs"),
  dispersion: () => require("./dispersion.cjs"),
  thermo: () => require("./thermo.cjs"),
  delay: () => require("./delay.cjs"),
  backside: () => require("./backside.cjs"),
  tolerance: () => require("./tolerance.cjs"),
  response: () => require("./response.cjs"),
  ports: () => require("./ports.cjs"),
  anisotropic: () => require("./anisotropic.cjs"),
  finite: () => require("./finite.cjs"),
  supplier_receiver: () => require("./supplier_receiver.cjs"),
  coating_batch: () => require("./coating_batch.cjs"),
  calibrate: () => require("./calibrate.cjs"),
  filmbeat: () => require("./filmbeat.cjs"),
  wavebeat: () => require("./wavebeat.cjs"),
  screens: () => require("./screens.cjs"),
  waves: () => require("./waves.cjs"),
  modes: () => require("./modes.cjs"),
  grating: () => require("./grating.cjs"),
  beam: () => require("./beam.cjs"),
  film: () => require("./film.cjs"),
};

function solve(input) {
  if (Array.isArray(input)) return input.map(solve);
  if (input?.task==="select") return require("./compact.cjs")(input,kernels);
  if (input?.task==="capabilities") return Object.keys(kernels);
  if (input?.task==="guide") {
    const catalog=require("./catalog.cjs")
    const name=input.model
    if(typeof name!=="string"||!Object.hasOwn(catalog,name))
      throw Error("Expected a model name from the catalog")
    const fs=require("node:fs"),path=require("node:path")
    const record=catalog[name]
    const local=path.join(__dirname,"guides",path.basename(record.guide))
    const file=fs.existsSync(local)?local:path.join(__dirname,"..",record.guide)
    return {model:name,...record,markdown:fs.readFileSync(file,"utf8"),
      example:require("./examples.cjs")[name]}
  }
  if (input?.task==="catalog") return require("./catalog.cjs");
  if (input?.task==="examples") return require("./examples.cjs");
  if (!Object.hasOwn(kernels,input?.task)) throw new Error("unknown task");
  return {kind:"calculation", input, result:kernels[input.task]()(input)};
}

function run(json) {
  return JSON.stringify(solve(JSON.parse(json)),(_,v)=>{
    if (typeof v==="number" && !Number.isFinite(v)) throw new Error("nonfinite result");
    return v;
  });
}

module.exports = run;
if (require.main===module) {
  if (process.argv[2]==="--jsonl") {
    const lines = require("node:readline").createInterface({input:process.stdin,crlfDelay:Infinity});
    async function stream() {
      let line = 0;
      for await (const json of lines) {
        line++;
        let record;
        try {
          record = '{"line":'+line+',"ok":true,"data":'+run(json)+'}';
        } catch (error) {
          record = JSON.stringify({line,ok:false,error:error.message});
          process.exitCode = 1;
        }
        if (!process.stdout.write(record+"\n"))
          await require("node:events").once(process.stdout,"drain");
      }
    }
    stream().catch(error=>{console.error(error.message); process.exitCode=1;});
  } else {
    try {
      console.log(run(require("node:fs").readFileSync(0,"utf8")));
    } catch (e) {
      console.error(e.message);
      process.exitCode = 1;
    }
  }
}
