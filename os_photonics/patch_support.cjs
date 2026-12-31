'use strict'

// Rotate by pi about x and put the substrate at z'=0. Both systems
// remain right-handed. subvoxel uses transported normal x,y axes.
module.exports=function supportModel(lattice,support,plane_nm,angle_deg,azimuth_deg,jones,rows) {
  const {wavelength_nm,background_n,pitch_nm,cells,origin_nm}=lattice
  const {n:substrate_n,gap_nm,...controls}=support
  const phi=(azimuth_deg%360)*Math.PI/180
  const c=Math.cos(phi), s=Math.sin(phi)
  const phase=2*Math.PI*background_n/wavelength_nm*plane_nm*Math.cos(angle_deg*Math.PI/180)
  const a=Math.cos(phase), b=Math.sin(phase)
  function project(p,t) {
    const x=p*jones[0][0]+t*jones[1][0], y=p*jones[0][1]+t*jones[1][1]
    return [a*x-b*y,b*x+a*y]
  }
  // At contact, index z' from the last row so the first center is
  // exactly pitch/2 even for fractional pitches. Never insert an air film.
  const offset=gap_nm===0?rows-1:0
  return {task:'subvoxel',wavelength_nm,background_n,substrate_n,pitch_nm,
    cells:cells.map(({ijk:[x,y,z],n})=>({ijk:[x,-y,offset-z],n})),
    origin_nm:[origin_nm[0],-origin_nm[1],gap_nm===0?pitch_nm/2:plane_nm-origin_nm[2]],
    angle_deg:Math.abs(angle_deg),incident_azimuth_deg:(-(azimuth_deg%360)+(angle_deg<0?180:0))%360,
    polarization:[project(c,-s),project(-s,-c)],...controls}
}
