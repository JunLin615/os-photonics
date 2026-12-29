'use strict'
const strips=require('../os_photonics/strips.cjs')
const sample=require('../os_photonics/examples.cjs').strips
for (const polarization of ['TE','TM']) {
  const test=strips({...sample,polarization,ridge_n:1})
  if (!(test.max_change<1e-12 && test.mean_loss===0)) throw Error('vacuum translation')
  const loss=strips({...sample,polarization})
  if (!(loss.loss_by_period[0]>0 && loss.max_change<.0004 &&
    Math.abs(loss.loss_by_period[0]-loss.loss_by_period[1])<1e-8)) throw Error('finite symmetry')
}
