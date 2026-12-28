/* Snap Lab engine. Loose atoms move at random and bond when they meet.
   Told to it: bond slots per atom, bond length (sum of card bond radii), typical angle per bond type
   (median of the measured angles in cards/data/shapes.csv), and average bond energies (textbook).
   Not told: any molecule, ring size or formula.
   Toy limits: all atoms weigh the same, one rounded barrier per kind of reaction, no charges or hydrogen bonds. */
const factory = function (root) {
const EL = { H: { slots: 1, r: .31 }, C: { slots: 4, r: .73 }, N: { slots: 3, r: .71 }, O: { slots: 2, r: .66 } };
const ANG = { C: { ss: 110.3, ds: 122.5, dd: 179.75, st: 180 }, N: { ss: 111, ds: 112.94, dd: 180, st: 180 }, O: { ss: 108.5, ds: 118, dd: 180, st: 180 } };
// average bond energies, kJ/mol, for single, double, triple
const D = { HH: [436], CH: [413], HN: [391], HO: [463], CC: [347, 614, 839], CN: [305, 615, 891], CO: [358, 745, 1072], NN: [163, 418, 945], NO: [201, 607], OO: [146, 498] };
const key = (a, b) => a < b ? a + b : b + a;
const KB = 2500, KA = 500;
// push needed before anything can happen, kJ/mol: an open atom stealing a partner, and two finished molecules swapping
const PUSH = { steal: 35, swap: 120 };
function lab(opt) {
  let s = (opt.seed || 1) % 2147483647; const rnd = () => (s = s * 16807 % 2147483647) / 2147483647;
  const gs = () => Math.sqrt(-2 * Math.log(rnd() + 1e-12)) * Math.cos(6.283185 * rnd());
  const A = []; for (const e in opt.mix) for (let i = 0; i < opt.mix[e]; i++) A.push(e);
  const n = A.length, size = opt.size || 1.9 * Math.cbrt(n) + 3, P = new Float64Array(3 * n), Q = new Float64Array(3 * n), FO = new Float64Array(3 * n);
  for (let i = 0; i < n; i++) { let ok = 0, t = 0; while (!ok) { ok = 1; for (let k = 0; k < 3; k++) P[3 * i + k] = (rnd() - .5) * 2 * size * .8; if (++t < 200) for (let j = 0; j < i; j++) if ((P[3*i]-P[3*j])**2 + (P[3*i+1]-P[3*j+1])**2 + (P[3*i+2]-P[3*j+2])**2 < 3) { ok = 0; break } } for (let k = 0; k < 3; k++) Q[3 * i + k] = gs() * 4 }
  const nb = A.map(() => new Map());            // neighbour -> bond order
  const used = i => { let u = 0; for (const o of nb[i].values()) u += o; return u }, free = i => EL[A[i]].slots - used(i);
  const L = { A, n, P, nb, size, T: opt.T || 2500, tick: 0, made: 0, wrong: opt.angle || 0 };
  const r0 = (i, j, o = 1) => (EL[A[i]].r + EL[A[j]].r) * [0, 1, .88, .79][o];
  const E = (i, j, o) => { const t = D[key(A[i], A[j])]; return o < 1 ? 0 : t[o - 1] === undefined ? -1e4 : t[o - 1] };
  const target = (c, x, y) => { if (L.wrong) return L.wrong; const a = Math.max(x, y), b = Math.min(x, y), t = ANG[A[c]]; return t ? a == 1 ? t.ss : a == 2 ? b == 1 ? t.ds : t.dd : t.st : 180 };
  const cos = (i, c, j) => { let d = 0, u = 0, v = 0; for (let k = 0; k < 3; k++) { const a = P[3*i+k]-P[3*c+k], b = P[3*j+k]-P[3*c+k]; d += a*b; u += a*a; v += b*b } return d / Math.sqrt(u * v + 1e-9) };
  // cost of the angles atom c would have at its bonds if j joined with order o
  const strain = (c, j, o) => { let e = 0; for (const [i, q] of nb[c]) if (i !== j) { const z = cos(i, c, j) - Math.cos(target(c, q, o) * Math.PI / 180); e += KA / 2 * z * z } return e };
  const link = (i, j, o) => { if (o > 0) { nb[i].set(j, o); nb[j].set(i, o) } else { nb[i].delete(j); nb[j].delete(i) } };
  const yes = d => d <= 0 || rnd() < Math.exp(-d / (.008314 * L.T));
  L.step = () => {
    const kT = .008314 * L.T, dt = .012, g = 1.2; FO.fill(0); const near = [];
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
      const x = P[3*j]-P[3*i], y = P[3*j+1]-P[3*i+1], z = P[3*j+2]-P[3*i+2], d2 = x*x + y*y + z*z; if (d2 > 9) continue;
      const o = nb[i].get(j); if (o) { if (d2 < 36) near.push(i, j); continue }
      const d = Math.sqrt(d2) + 1e-6, h = (A[i] == 'H') + (A[j] == 'H'), sg = h == 2 ? 2 : h ? 2.3 : 2.75; if (d < 2.6) near.push(i, j);
      let shared = 0; for (const k of nb[i].keys()) if (nb[j].has(k)) { shared = 1; break }
      let f = 0; if (!shared) { if (free(i) && free(j)) f = d < 2.9 && d > r0(i, j) ? 25 : 0; else if (d < sg) f = -120 * (sg - d) }
      if (f) { f /= d; FO[3*i] += f*x; FO[3*i+1] += f*y; FO[3*i+2] += f*z; FO[3*j] -= f*x; FO[3*j+1] -= f*y; FO[3*j+2] -= f*z }
    }
    for (let c = 0; c < n; c++) {
      const B = [...nb[c]];
      for (const [j, o] of B) if (j > c) { let q = 0; const v = [0, 0, 0]; for (let k = 0; k < 3; k++) { v[k] = P[3*j+k]-P[3*c+k]; q += v[k]*v[k] } const d = Math.sqrt(q) + 1e-9, f = Math.max(-600, Math.min(600, KB * (d - r0(c, j, o)))) / d; for (let k = 0; k < 3; k++) { FO[3*c+k] += f*v[k]; FO[3*j+k] -= f*v[k] } }
      for (let a = 0; a < B.length; a++) for (let b = a + 1; b < B.length; b++) {
        const i = B[a][0], j = B[b][0], c0 = Math.cos(target(c, B[a][1], B[b][1]) * Math.PI / 180); let u = 0, v = 0, w = 0; const p = [0,0,0], q = [0,0,0];
        for (let k = 0; k < 3; k++) { p[k] = P[3*i+k]-P[3*c+k]; q[k] = P[3*j+k]-P[3*c+k]; u += p[k]*p[k]; v += q[k]*q[k]; w += p[k]*q[k] }
        u = Math.sqrt(u) + 1e-6; v = Math.sqrt(v) + 1e-6; const cs = w / (u*v), m = -KA * (cs - c0);
        for (let k = 0; k < 3; k++) { const fi = m * (q[k]/(u*v) - cs*p[k]/(u*u)), fj = m * (p[k]/(u*v) - cs*q[k]/(v*v)); FO[3*i+k] += fi; FO[3*j+k] += fj; FO[3*c+k] -= fi + fj }
      }
    }
    const a = Math.exp(-g * dt), b = Math.sqrt(kT * (1 - a * a));
    for (let i = 0; i < n; i++) { let r = 0; for (let k = 0; k < 3; k++) { const q = 3*i+k; Q[q] = (Q[q] + Math.max(-900, Math.min(900, FO[q])) * dt) * a + b * gs(); P[q] += Q[q] * dt; r += P[q]*P[q] } r = Math.sqrt(r); if (r > L.size) for (let k = 0; k < 3; k++) Q[3*i+k] -= P[3*i+k] / r * (r - L.size) * 6 }
    if (++L.tick % 4 == 0) react(near);
  };
  const dist = (i, j) => Math.hypot(P[3*i]-P[3*j], P[3*i+1]-P[3*j+1], P[3*i+2]-P[3*j+2]);
  function react(near) {
    for (let q = 0; q < near.length; q += 2) {
      let i = near[q], j = near[q + 1]; if (rnd() < .5) [i, j] = [j, i]; const o = nb[i].get(j) || 0, d = dist(i, j), fi = free(i), fj = free(j);
      if (fi && fj && o < 3 && E(i, j, o + 1) > 0) {            // two open slots: snap, or tighten the bond
        if (o ? rnd() < .1 : d < 1.35 * r0(i, j)) if (yes(strain(i, j, o + 1) + strain(j, i, o + 1) - Math.max(0, 0))) { link(i, j, o + 1); L.made++ }
      } else if (!o && fi && !fj && d < 1.5 * r0(i, j)) {        // an open atom steals a partner
        const B = [...nb[j]], [k, w] = B[rnd() * B.length | 0]; if (yes(Math.max(PUSH.steal, E(j, k, w) - E(j, k, w - 1) - E(i, j, 1) + strain(j, i, 1)))) { link(j, k, w - 1); link(i, j, 1) }
      } else if (!o && !fi && !fj && d < 2.3 && rnd() < .3) {   // two full molecules swap partners
        const B = [...nb[i]], C = [...nb[j]], [k, w] = B[rnd() * B.length | 0], [l, v] = C[rnd() * C.length | 0]; if (k == j || l == i || k == l || dist(k, l) > 3.2) continue; const m = nb[k].get(l) || 0; if (E(k, l, m + 1) < 0) continue;
        if (yes(Math.max(PUSH.swap, E(i, k, w) - E(i, k, w - 1) + E(j, l, v) - E(j, l, v - 1) - E(i, j, 1) - (E(k, l, m + 1) - E(k, l, m)) + strain(i, j, 1) + strain(j, i, 1)))) { link(i, k, w - 1); link(j, l, v - 1); link(i, j, 1); link(k, l, m + 1) }
      } else if (o && rnd() < .5) {                             // heat can knock a bond loose
        const e = E(i, j, o) - E(i, j, o - 1) - strain(i, j, o) - strain(j, i, o); if (yes(Math.max(40, e))) link(i, j, o - 1)
      }
    }
  }
  L.molecules = () => { const seen = new Uint8Array(n), out = []; for (let i = 0; i < n; i++) if (!seen[i]) { const m = [i]; seen[i] = 1; for (let k = 0; k < m.length; k++) for (const j of nb[m[k]].keys()) if (!seen[j]) { seen[j] = 1; m.push(j) } out.push(m) } return out };
  L.formula = m => { const c = {}; m.forEach(i => c[A[i]] = (c[A[i]] || 0) + 1); return ['C', 'H', 'N', 'O'].filter(e => c[e]).map(e => e + (c[e] > 1 ? c[e] : '')).join('') };
  // smallest ring through each bond, as a set of rings
  L.rings = () => { const R = new Map(); for (let i = 0; i < n; i++) for (const j of nb[i].keys()) if (j > i) { const pr = new Map([[i, -1]]), q = [i]; let hit = 0; for (let h = 0; h < q.length && !hit; h++) for (const k of nb[q[h]].keys()) if (!(q[h] == i && k == j) && !pr.has(k)) { pr.set(k, q[h]); if (k == j) { hit = 1; break } q.push(k) } if (hit) { const r = []; for (let k = j; k != -1; k = pr.get(k)) r.push(k); if (r.length < 13) R.set([...r].sort((a, b) => a - b).join(), r) } } return [...R.values()] };
  L.open = () => { let c = 0; for (let i = 0; i < n; i++) c += free(i); return c };
  L.sig = m => { let c = m.map(i => A[i]); const ix = new Map(m.map((i, k) => [i, k])); for (let r = 0; r < 4; r++) c = m.map((i, k) => c[k] + '(' + [...nb[i]].map(([j, o]) => '-=#'[o - 1] + c[ix.get(j)]).sort().join('') + ')').map(t => { let h = 7; for (let k = 0; k < t.length; k++) h = (h * 31 + t.charCodeAt(k)) | 0; return A[0] && (h >>> 0).toString(36) }); return c.sort().join('.') };
  L.angle = (i, c, j) => Math.acos(Math.max(-1, Math.min(1, cos(i, c, j)))) * 180 / Math.PI;
  return L;
}
root.Snap = { lab, EL, ANG };
};
const place = typeof module !== 'undefined' ? module.exports : window;
factory(place);
place.Snap.source = factory.toString();   // lets a page run the engine in a background worker
