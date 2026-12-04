// Run after scripts/visualize_persistence.jl: node test/test_persistence_view.cjs
const fs = require('node:fs');
const vm = require('node:vm');
const assert = require('node:assert/strict');
const path = require('node:path');
const html = fs.readFileSync(path.join(__dirname, '../results/persistence_comparison.html'), 'utf8');
const code = html.match(/<script>([\s\S]*?)<\/script>/)[1];
const elements = {
  time: {value: '0', addEventListener() {}},
  profiles: {innerHTML: ''}, clock: {textContent: ''},
};
const context = vm.createContext({document: {getElementById: id => elements[id]}});
vm.runInContext(code, context);
for (const k of [0, 75, 150]) {
  elements.time.value = String(k);
  vm.runInContext('draw()', context);
  assert.equal(elements.clock.textContent, `${k * 2} 秒`);
  assert.equal((elements.profiles.innerHTML.match(/<circle/g) || []).length, 160);
  assert.equal((elements.profiles.innerHTML.match(/<polyline/g) || []).length, 2);
  assert(!/NaN|undefined|Infinity/.test(elements.profiles.innerHTML));
}
assert(!/__FRAMES__|__SVG__|__LABELS__/.test(html));
assert(!html.includes('__CONDITIONS__'));
assert(html.includes('id="conditions"'));
console.log('Persistence viewer: first, middle and final frames passed.');
