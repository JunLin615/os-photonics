'use strict';
// Keep the standalone invocation for tests that rely on a process boundary.
// Synchronous numeric tests share loaded solver modules, in shell glob order.
const {spawnSync} = require('node:child_process');
const {readFileSync} = require('node:fs');
const {resolve} = require('node:path');
const {performance} = require('node:perf_hooks');
const files = process.argv.slice(2);
if (!files.length) throw new Error('expected tests/*.cjs');
const standalone = /\b(?:process|globalThis|global|child_process|setTimeout|setInterval|setImmediate|async|Promise|fetch|worker_threads)\b|require\.(?:main|cache)|node:(?:test|fs|net|http)/;
const elapsed = [];
let isolated = 0;
process.on('exit', () => {
  if (elapsed.length !== files.length && !process.exitCode) process.exitCode = 1;
});
const start = performance.now();
for (const name of files) {
  const file = resolve(name);
  const before = performance.now();
  try {
    if (standalone.test(readFileSync(file, 'utf8'))) {
      isolated++;
      const run = spawnSync(process.execPath, [file], {stdio:'inherit'});
      if (run.error) throw run.error;
      if (run.status !== 0) throw new Error(String(run.signal || run.status));
    } else {
      delete require.cache[file];
      require(file);
    }
  } catch (error) {
    console.error('Failed in', name);
    throw error;
  }
  elapsed.push({name, ms: Math.round(performance.now() - before)});
}
console.log('JS tests', files.length, 'isolated', isolated, 'total ms',
            Math.round(performance.now()-start), 'slowest', elapsed.sort((a,b)=>b.ms-a.ms).slice(0,5));
