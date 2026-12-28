/* Do ring sizes come from the real angles? Same atoms, same rules, only the angle changes.
   node cards/snap/ring_test.js   -> writes cards/snap/ring_test.csv */
const { Snap } = require('./snap.js'), fs = require('fs'), path = require('path');
const seeds = +process.argv[2] || 12, steps = 30000, rows = ['angle_rule,seed,ring3,ring4,ring5,ring6,ring7,ring8plus,open_slots'];
for (const [name, angle] of [['measured', 0], ['all 90', 90], ['all 140', 140]]) {
  const tot = {};
  for (let s = 1; s <= seeds; s++) {
    const L = Snap.lab({ mix: { C: 60, H: 60 }, T: 2500, seed: 100 + s * 7919, angle }); for (let k = 0; k < steps; k++) L.step();
    const c = [0, 0, 0, 0, 0, 0]; L.rings().forEach(r => c[Math.min(5, r.length - 3)]++); rows.push([name, s, ...c, L.open()].join());
    c.forEach((v, i) => tot[i] = (tot[i] || 0) + v);
  }
  console.log(name, 'rings of 3,4,5,6,7,8+:', Object.values(tot).join(' '));
}
fs.writeFileSync(path.join(__dirname, 'ring_test.csv'), rows.join('\n') + '\n');
