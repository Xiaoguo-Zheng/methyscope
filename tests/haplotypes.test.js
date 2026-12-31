'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const Hap = require('../docs/haplotypes.js');

test('two-sided Fisher and within-window BH', () => {
  assert.ok(Math.abs(Hap.fisher(1, 9, 11, 3) - 0.00275945618522) < 1e-12);
  const rows = Hap.parse('chr1:1-5\tCC\t5\t1,2\tHP1\tPS1\nchr1:1-5\tTC\t5\t1,2\tHP2\tPS1');
  const a = Hap.analyze(rows, 0, 2);
  assert.equal(a.tests, 2);
  assert.equal(a.stats[0].delta, 1);
  assert.equal(a.stats[1].delta, 0);
  assert.equal(a.stats[1].q, 1);
  assert.ok(Math.abs(a.stats[0].q - 4 / 252) < 1e-12);
  assert.equal(Hap.analyze(rows, 0, 1).stats[0].q, a.stats[0].p);
  assert.equal(Hap.analyze(rows, 0, 2, 6).tests, 0);
});
test('missing calls, signed LD, unphased data and half-open coordinates', () => {
  const r = Hap.parse('chr7:1-9\tCCT\t10\t1:2:3\nchr7:1-9\tTTC\t10\t1,2,3\nchr7:1-9\tTNN\t1\t1,2,3');
  const a = Hap.analyze(r, 0, 3);
  assert.deepEqual(a.sites, [0, 1, 2]);
  assert.deepEqual(
    a.ld.map((p) => p.value),
    [1, -1, -1],
  );
  assert.deepEqual(
    a.stats.map((s) => s.cov),
    [21, 20, 20],
  );
  assert.equal(a.tests, 0);
  assert.equal(a.stats[0].p, null);
  assert.equal(Hap.analyze(r, 1, 3, 1, 21).ld[0].value, null);
  assert.equal(Hap.analyze(r, 1, 2).n, 20);
});
test('do not mix phase sets or malformed haplotypes', () => {
  const line = 'chr7:1-9\tCT\t10\t1,2\tHP1';
  assert.throws(() => Hap.parse(line));
  assert.throws(() => Hap.parse('chr7:1-9\tCT\t10\t3,1'));
  assert.throws(() => Hap.parse('chr7:1-9\tCT\t10\t3'));
  const rows = Hap.parse(line + '\tA\n' + line + '\tB');
  assert.throws(() => Hap.analyze(rows, 0, 3));
});
