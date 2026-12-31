// Shared reference track geometry for Canvas, SVG, PDF and PNG.
'use strict';
const GeneRef = (() => {
  const red = '#b91c1c',
    gray = '#56647a';
  const escape = (s) => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
  function layout(rows, project, left, right, compact = false) {
    const lanes = [],
      models = [],
      font = compact ? 11 : 15,
      pitch = compact ? 31 : 46,
      half = compact ? 4.5 : 7;
    const measure =
      typeof document !== 'undefined' ? document.createElement('canvas').getContext('2d') : null;
    if (measure) measure.font = 'bold ' + font + 'px Arial, sans-serif';
    for (const g of [...rows].sort((a, b) => a.start - b.start || a.end - b.end)) {
      const x1 = Math.max(left, project(g.start)),
        x2 = Math.min(right, project(g.end));
      if (!(x2 > x1)) continue;
      const strand = g.strand === '+' ? 1 : g.strand === '-' ? -1 : 0;
      const name = String(g.name || 'Unnamed');
      const label =
        (name.length > 26 ? name.slice(0, 23) + '…' : name) +
        (strand === 1 ? ' (+) →' : strand === -1 ? ' (−) ←' : ' (.)');
      const w = (measure ? measure.measureText(label).width : font * label.length * 0.68) + 6;
      const tx = Math.max(left, Math.min(right - w, strand === -1 ? x2 - w : x1));
      let lane = lanes.findIndex((end) => end + 12 < Math.min(x1, tx));
      if (lane < 0) lane = lanes.length;
      lanes[lane] = Math.max(x2, tx + w);
      const cy = lane * pitch + (compact ? 20 : 29);
      const exons = (g.exons || [])
        .map(([a, b]) => [Math.max(x1, project(a)), Math.min(x2, project(b))])
        .filter(([a, b]) => b > a)
        .sort((a, b) => a[0] - b[0]);
      const arrows = [];
      function mark(a, b, inside) {
        if (!strand || b - a < (inside ? 20 : 12)) return;
        const n = Math.max(1, Math.floor((b - a) / (compact ? 24 : 34)));
        for (let i = 0; i < n; i++) {
          const x = a + ((b - a) * (i + 0.5)) / n,
            r = compact ? 2.9 : 4.1;
          arrows.push({
            tail: x - strand * r * 0.68,
            tip: x + strand * r * 0.68,
            r,
            color: inside ? '#fff' : red,
          });
        }
      }
      let cursor = x1;
      for (const [a, b] of exons) {
        mark(cursor, a, false);
        mark(Math.max(cursor, a), b, true);
        cursor = Math.max(cursor, b);
      }
      mark(cursor, x2, false);
      models.push({ x1, x2, tx, cy, label, name, strand, exons, arrows, color: strand ? red : gray });
    }
    return { models, font, half, height: Math.max(1, lanes.length) * pitch };
  }
  function svg({ models, font, half }, y) {
    const parts = [];
    for (const g of models) {
      const cy = y + g.cy;
      parts.push(
        '<g data-strand="' +
          (g.strand === 1 ? '+' : g.strand === -1 ? '-' : '.') +
          '" fill="' +
          g.color +
          '"><title>' +
          escape(g.name) +
          ' · ' +
          (g.strand === 1 ? 'Forward strand' : g.strand === -1 ? 'Reverse strand' : 'Unknown strand') +
          '</title>',
        '<text x="' +
          g.tx +
          '" y="' +
          (cy - half - 5) +
          '" font-family="Arial, sans-serif" font-size="' +
          font +
          '" font-weight="bold">' +
          escape(g.label) +
          '</text>',
        '<path d="M' + g.x1 + ' ' + cy + 'H' + g.x2 + '" stroke="' + g.color + '" stroke-width="1.5"/>',
      );
      for (const [a, b] of g.exons)
        parts.push(
          '<rect x="' +
            a +
            '" y="' +
            (cy - half) +
            '" width="' +
            Math.max(0.8, b - a) +
            '" height="' +
            2 * half +
            '"/>',
        );
      for (const { tail, tip, r, color } of g.arrows)
        parts.push(
          '<path d="M' +
            tail +
            ' ' +
            (cy - r) +
            'L' +
            tip +
            ' ' +
            cy +
            'L' +
            tail +
            ' ' +
            (cy + r) +
            '" fill="none" stroke="' +
            color +
            '" stroke-width="1.65" stroke-linejoin="round"/>',
        );
      parts.push('</g>');
    }
    return parts.join('');
  }
  function paint(ctx, { models, font, half }, y) {
    ctx.save();
    ctx.font = 'bold ' + font + 'px Arial, sans-serif';
    ctx.textAlign = 'left';
    ctx.textBaseline = 'alphabetic';
    for (const g of models) {
      const cy = y + g.cy;
      ctx.fillStyle = ctx.strokeStyle = g.color;
      ctx.fillText(g.label, g.tx, cy - half - 5);
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      ctx.moveTo(g.x1, cy);
      ctx.lineTo(g.x2, cy);
      ctx.stroke();
      for (const [a, b] of g.exons) ctx.fillRect(a, cy - half, Math.max(0.8, b - a), half * 2);
      for (const { tail, tip, r, color } of g.arrows) {
        ctx.lineWidth = 1.65;
        ctx.strokeStyle = color;
        ctx.beginPath();
        ctx.moveTo(tail, cy - r);
        ctx.lineTo(tip, cy);
        ctx.lineTo(tail, cy + r);
        ctx.stroke();
      }
    }
    ctx.restore();
  }
  function promoter(g) {
    if (g.strand === '+') return [Math.max(0, g.start - 2000), g.start];
    if (g.strand === '-') return [g.end, g.end + 2000];
    return null;
  }
  return { layout, svg, paint, promoter };
})();
if (typeof module !== 'undefined') module.exports = GeneRef;
