'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const GeneRef = require('../docs/genes.js');

test('strand geometry, clipping, label packing and unknown strands', () => {
  const genes = ['+', '-', '.'].map(strand => ({
    strand, start: 2, end: 450, name: 'A&B', exons: [[2,55],[350,450]]
  }));
  const track = GeneRef.layout(genes,x=>x,20,400);
  const [forward,reverse,unknown]=track.models;
  assert.equal(forward.x1,20);
  assert.equal(reverse.x2,400);
  assert.ok(forward.arrows.length && forward.arrows.every(a=>a.tip>a.tail));
  assert.ok(reverse.arrows.length && reverse.arrows.every(a=>a.tip<a.tail));
  assert.equal(unknown.arrows.length,0);
  assert.equal(new Set(track.models.map(g=>g.cy)).size,3);
  const svg=GeneRef.svg(track,0);
  assert.match(svg,/A&amp;B/);
  assert.match(svg,/→/);
  assert.match(svg,/←/);
  assert.match(svg,/Unknown strand/);
});
test('upstream promoter follows the annotated direction and chromosome start', () => {
  const g = {start:3000, end:4500};
  assert.deepEqual(GeneRef.promoter({...g,strand:'+'}),[1000,3000]);
  assert.deepEqual(GeneRef.promoter({...g,strand:'-'}),[4500,6500]);
  assert.deepEqual(GeneRef.promoter({...g,start:70,strand:'+'}),[0,70]);
  assert.equal(GeneRef.promoter(g),null);
});
