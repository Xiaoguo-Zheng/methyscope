/* CpG positions are zero-based internally. Alleles are never imputed. */
'use strict';
const Hap = (() => {
  function parse(text, base = 1) {
    const rows = [];
    for (const [i, line] of text.split(/\r?\n/).entries()) {
      if (!line.trim() || line.startsWith('#') || /^(probe|region|block)(_id)?\t/i.test(line)) continue;
      let [block, calls, n, coords, hp = 'U', ps = ''] = line.trim().split('\t');
      const chr = block.split(/[:,]/)[0];
      calls = (calls || '').toUpperCase().replace(/1/g, 'C').replace(/0/g, 'T').replace(/[.-]/g, 'N');
      const sites = (coords || '').split(/[,:]/).map((x) => Number(x) - base);
      if (
        !chr ||
        !/^[CTN]+$/.test(calls) ||
        !Number.isSafeInteger(+n) ||
        +n < 1 ||
        !coords ||
        sites.length !== calls.length ||
        sites.some((p, k) => !Number.isSafeInteger(p) || p < 0 || (k && p <= sites[k - 1])) ||
        !['HP1', 'HP2', 'U'].includes(hp) ||
        (hp !== 'U' && (!ps || ps === '.' || ps === 'NA'))
      ) {
        throw Error(
          'Check haplotype line ' +
            (i + 1) +
            ' (block, CT string, count, ordered positions, optional HP and phase set)',
        );
      }
      rows.push({ chr, block, calls, n: +n, sites, hp, ps });
    }
    if (!rows.length) throw Error('No haplotypes found');
    return rows;
  }
  // Conditional two-sided Fisher test using adjacent hypergeometric probabilities.
  function fisher(a, b, c, d) {
    const n = a + b + c + d,
      k = a + c,
      m = a + b,
      lo = Math.max(0, m + k - n),
      hi = Math.min(k, m);
    const logp = [0];
    for (let i = lo; i < hi; i++)
      logp.push(logp[i - lo] + Math.log(((k - i) * (m - i)) / ((i + 1) * (n - k - m + i + 1))));
    const peak = logp.reduce((x, y) => Math.max(x, y), -Infinity);
    let selected = 0,
      total = 0;
    for (const x of logp) {
      const p = Math.exp(x - peak);
      total += p;
      if (x <= logp[a - lo] + 1e-9) selected += p;
    }
    return Math.min(1, selected / total);
  }
  function analyze(rows, start, end, minHP = 5, minLD = 20) {
    const blocks = new Set(rows.map((r) => JSON.stringify([r.chr, r.block, r.ps])));
    if (blocks.size > 1) throw Error('Select one block and phase set at a time');
    const sites = [...new Set(rows.flatMap((r) => r.sites.filter((p) => p >= start && p < end)))].sort(
      (a, b) => a - b,
    );
    if (sites.length > 100) throw Error('More than 100 CpGs in this block. Zoom in.');
    const idx = new Map(sites.map((p, i) => [p, i])),
      merged = new Map();
    for (const r of rows) {
      const v = Array(sites.length).fill('N');
      r.sites.forEach((p, j) => {
        if (idx.has(p)) v[idx.get(p)] = r.calls[j];
      });
      if (v.every((x) => x === 'N')) continue;
      const seq = v.join(''),
        key = r.hp + seq;
      if (!merged.has(key)) merged.set(key, { hp: r.hp, seq, n: 0 });
      merged.get(key).n += r.n;
    }
    const patterns = [...merged.values()].sort(
      (a, b) => a.hp.localeCompare(b.hp) || b.n - a.n || a.seq.localeCompare(b.seq),
    );
    const n = patterns.reduce((s, x) => s + x.n, 0);
    if (n > 1e7 || patterns.length * sites.length ** 2 > 4e7)
      throw Error('Select a smaller block for pairwise analysis');
    const stats = sites.map((pos, i) => {
      let a = 0,
        b = 0,
        c = 0,
        d = 0,
        met = 0,
        cov = 0;
      for (const row of patterns) {
        const v = row.seq[i];
        if (v === 'N') continue;
        cov += row.n;
        if (v === 'C') met += row.n;
        if (row.hp === 'HP1') {
          if (v === 'C') a += row.n;
          else b += row.n;
        }
        if (row.hp === 'HP2') {
          if (v === 'C') c += row.n;
          else d += row.n;
        }
      }
      const ok = a + b >= minHP && c + d >= minHP;
      if (ok && Math.min(a + b, c + d) > 1e5)
        throw Error('Too many phased calls for an interactive exact test');
      return {
        pos,
        cov,
        met,
        a,
        b,
        c,
        d,
        delta: ok ? a / (a + b) - c / (c + d) : null,
        p: ok ? fisher(a, b, c, d) : null,
        q: null,
      };
    });
    const tests = stats.filter((x) => x.p !== null).sort((a, b) => a.p - b.p);
    let q = 1;
    for (let i = tests.length - 1; i >= 0; i--) {
      q = Math.min(q, (tests[i].p * tests.length) / (i + 1));
      tests[i].q = q;
    }
    const ld = [];
    for (let i = 0; i < sites.length; i++)
      for (let j = i + 1; j < sites.length; j++) {
        let a = 0,
          b = 0,
          c = 0,
          d = 0;
        for (const r of patterns) {
          switch (r.seq[i] + r.seq[j]) {
            case 'CC':
              a += r.n;
              break;
            case 'CT':
              b += r.n;
              break;
            case 'TC':
              c += r.n;
              break;
            case 'TT':
              d += r.n;
          }
        }
        const den = (a + b) * (a + c) * (b + d) * (c + d),
          det = a * d - b * c,
          pairN = a + b + c + d;
        ld.push({ i, j, n: pairN, value: den && pairN >= minLD ? (det * Math.abs(det)) / den : null });
      }
    return { sites, patterns, n, stats, ld, tests: tests.length };
  }
  return { parse, analyze, fisher };
})();
if (typeof module !== 'undefined') module.exports = Hap;
