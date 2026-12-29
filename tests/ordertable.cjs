'use strict'
const table=require('../os_photonics/ordertable.cjs')
const example=require('../os_photonics/examples.cjs').ordertable
function check(ok){if(!ok) throw Error('order export')}
const sample=table(example)
check(sample.intervals[0].status==='sampled')
check(sample.intervals[0].checks[1].interpolation>.0004)
check(table({...example,amplitude_atol:1e-5}).intervals[0].status==='unresolved')
const crossing=table({...example,wavelengths_nm:[780,820]})
check(crossing.intervals[0].status==='cutoff' && crossing.intervals[0].cutoffs_nm[0]===800)
