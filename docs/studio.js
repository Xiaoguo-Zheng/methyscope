'use strict';
const $ = (id) => document.getElementById(id);
const esc = (s) =>
  String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
const fmt = (x) => Math.round(x).toLocaleString('en-US'),
  short = (x) => String(+x.toPrecision(3));
const clip = (x, a, b) => Math.max(a, Math.min(b, x));
const colors = ['#136dac', '#e67e36', '#0b917b', '#9565bd', '#b54b71', '#49768e'];
const meth = '#cf573e',
  unmeth = '#246ca0',
  missing = '#e5ebee',
  ink = '#19334a',
  muted = '#536d7e';
const norm = (x) => x.replace(/^chr/i, '');
let chrom = 'chr7',
  lo = 100000,
  hi = 140000,
  source = '',
  tracks = [],
  manifest = {},
  table = [],
  stamp = 0,
  ready = false;
const locus = () => chrom + ':' + lo + '-' + hi;
const msg = (s, error = false) => {
  $('message').textContent = s;
  $('message').className = error ? 'error' : '';
};
const num = (id, m, max = 1000000) => clip(Math.round(+$(id).value || m), m, max);
const link = (name, params = {}) => '/api/' + name + '?' + new URLSearchParams(params);
async function get(name, params) {
  const r = await fetch(link(name, params), { cache: 'no-store' });
  if (!r.ok) throw Error((await r.json().catch(() => ({}))).error || 'Cannot read ' + name);
  return r.json();
}
function add(kind, name, rows, attrs = {}) {
  let t = { kind, name, rows, show: true, color: colors[tracks.length % colors.length], ...attrs };
  if (kind === 'hap') {
    t.blocks = new Map();
    for (const r of rows) {
      const k = JSON.stringify([r.chr, r.block, r.ps]);
      if (!t.blocks.has(k)) t.blocks.set(k, []);
      t.blocks.get(k).push(r);
    }
    t.block = t.blocks.keys().next().value;
  }
  tracks.push(t);
  return t;
}
function example() {
  source = 'Synthetic demo';
  tracks = [];
  manifest = {};
  chrom = 'chr7';
  lo = 100000;
  hi = 140000;
  let seed = 397;
  const rnd = () => (seed = (Math.imul(seed, 1664525) + 1013904223) >>> 0) / 4294967296;
  const make = (n, fn) => Array.from({ length: n }, (_, i) => fn(i));
  const gauss = (x, c, w) => Math.exp(-(((x - c) / w) ** 2));
  const step = 1000,
    values = make(40, (i) =>
      make(40, (j) =>
        Math.round(
          18 / (1 + Math.abs(i - j)) +
            (Math.floor(i / 13) === Math.floor(j / 13) ? 6 : 0) +
            75 * gauss(i, 11, 1) * gauss(j, 27, 1) +
            75 * gauss(j, 11, 1) * gauss(i, 27, 1),
        ),
      ),
    );
  add('contact', 'Hi-C', [], { matrix: { offset: lo, resolution: step, values, norm: 'NONE' } });
  add('shade', 'Promoter', [['chr7', 114000, 119000, 'Promoter']], { color: '#8295b1' });
  add('shade', 'DMR', [['chr7', 121000, 124500, 'DMR']], { color: '#e6ad40' });
  const signal = (kind, name, color, f) =>
    add(
      kind,
      name,
      make(320, (i) => ['chr7', 100000 + i * 125, 100125 + i * 125, f(i / 8) + rnd() * 0.18]),
      { color, unit: 'CPM' },
    );
  const a = (x) => 8 * gauss(x, 17, 2) + 2 * gauss(x, 28, 3) + 1.5 * gauss(x, 7, 1);
  const b = (x) => 3 * gauss(x, 17, 2) + 5 * gauss(x, 28, 3) + 0.8 * gauss(x, 7, 1);
  signal('chip', 'H3R2me2a · A', colors[0], a);
  signal('chip', 'H3R2me2a · B', colors[1], b);
  signal('diff', 'Δ H3R2me2a · B − A', colors[1], (x) => b(x) - a(x));
  for (const k of [0, 1]) {
    add(
      'pct',
      'DNA methylation · ' + (k ? 'B' : 'A'),
      make(143, (i) => {
        const x = i * 278 + 130,
          pos = 100000 + x;
        return [
          'chr7',
          pos,
          pos + 1,
          clip(
            76 - 68 * gauss(x / 1000, 16.5, 4) - k * 46 * gauss(x / 1000, 22, 2) + 20 * (rnd() - 0.5),
            1,
            100,
          ),
        ];
      }),
      { color: colors[k] },
    );
  }
  const sites = make(28, (i) => 110500 + 650 * i + Math.floor(rnd() * 350));
  const pats = [
    'CCCCCCCCCCCCCCCCCCCCCCCCCCCC',
    'CCCCCCCCTTCCCCCCCCCCCCCCCTTC',
    'TTTTTTTTTTTTTTTTTTTTTTTTTTTT',
    'CCCCCCCCCCNCCTTTTTCCCCCCCCCC',
    'CCCCCCCTTTTTTTTTTTTTTTTTTTTT',
    'TTTTTTTTTTTTTTTTTTTTTCCCCCCC',
    'TTTTTTTTTTTTTTTTTTTTTTTTTTTT',
    'CCCTTTTTTTTTTTTTTTTTCCTTTTTT',
    'TTTTTTTTTTTTTTTTTTTNNNNNNNNN',
    'CCCCCCCCCCCCCCCCCCCCCCCCCCCC',
    'CCTTTTTTTTTTTTTTTTTTTTTTTTTT',
    'TTTTTTTTTTTTCCTTTTTTTTTTTTTT',
  ];
  const txt = pats
    .map((s, i) =>
      [
        'chr7:110000-129000',
        s,
        [22, 14, 3, 5, 4, 3, 25, 11, 4, 2, 4, 6][i],
        sites.join(','),
        i < 6 ? 'HP1' : 'HP2',
        'PS1',
      ].join('\t'),
    )
    .join('\n');
  add('hap', 'CpG haplotypes', Hap.parse(txt, 0));
  for (const k of [0, 1])
    signal(
      'rna',
      'RNA-seq · ' + (k ? 'B' : 'A'),
      colors[k],
      (x) => (k ? 2 : 5) * [17, 21, 24, 29, 32].reduce((s, c) => s + gauss(x, c, 0.65), 0),
    );
  add('gene', 'Gene model', [
    {
      chr: 'chr7',
      start: 116000,
      end: 133000,
      name: 'Demo gene',
      strand: '+',
      exons: [17, 21, 24, 29, 32].map((x) => [100000 + x * 1000 - 500, 100000 + x * 1000 + 500]),
    },
  ]);
  controls();
  render();
}
function setLocus(str) {
  const m = str.replace(/,/g, '').match(/^([\w.-]+):(\d+)-(\d+)$/);
  if (!m || +m[3] <= +m[2] || +m[3] - m[2] > 2000000 || +m[3] > 1e10)
    throw Error('Use chrom:start-end, up to 2 Mb');
  chrom = m[1];
  lo = +m[2];
  hi = +m[3];
}
async function init() {
  try {
    if (location.protocol === 'file:' || location.hostname.endsWith('github.io')) return example();
    const m = await get('manifest');
    if (m.mode === 'demo' && !m.matrices?.length) return example();
    tracks = [];
    manifest = m;
    source = m.mode === 'server' ? 'Project · ' + m.genome : 'Local files';
    setLocus(m.default_locus || 'chr7:100000-140000');
    for (const [id, mat] of (m.matrices || []).entries())
      add('contact', mat.name, [], { id, res: 0, norm: 'NONE', bins: mat.resolutions });
    for (const [i, s] of (m.samples || []).entries())
      add('pct', s.id, [], { sid: s.id, show: i < 4, color: colors[i % colors.length] });
    for (const c of m.contrasts || []) add('dmr', c.id + ' · DMR', [], { cid: c.id, show: false });
    if (m.mode === 'server') add('gene', 'Gene models', [], { remote: true });
    controls();
    render();
  } catch (e) {
    msg('Project unavailable. Check the SSH tunnel. ' + e.message, true);
  }
}
function focusBlock(t) {
  const rows = t.blocks.get(t.block),
    ps = rows.flatMap((r) => r.sites);
  const a = ps.reduce((p, v) => Math.min(p, v)),
    b = ps.reduce((p, v) => Math.max(p, v));
  const pad = Math.max(15, Math.ceil((b - a) * 0.15));
  setLocus(rows[0].chr + ':' + Math.max(0, a - pad) + '-' + (b + pad + 1));
}
function controls() {
  $('source').textContent = source;
  for (const id of ['tracks', 'blocks', 'matrixOptions']) $(id).replaceChildren();
  function select(parent, name, list, onchange) {
    const l = document.createElement('label'),
      s = document.createElement('select');
    l.textContent = name;
    list.forEach(([key, title]) => s.add(new Option(title, key)));
    l.append(s);
    $(parent).append(l);
    s.onchange = () => onchange(s.value);
    return s;
  }
  for (const t of tracks) {
    const l = document.createElement('label'),
      c = document.createElement('input');
    c.type = 'checkbox';
    c.checked = t.show;
    c.onchange = () => {
      t.show = c.checked;
      render();
    };
    l.draggable = true;
    l.ondragstart = (e) => e.dataTransfer.setData('application/x-track-index', String(tracks.indexOf(t)));
    l.ondragover = (e) => e.preventDefault();
    l.ondrop = (e) => {
      e.preventDefault();
      const index = e.dataTransfer.getData('application/x-track-index');
      if (!index || !tracks[+index]) return;
      const to = tracks.indexOf(t),
        [item] = tracks.splice(+index, 1);
      tracks.splice(to, 0, item);
      controls();
      render();
    };
    l.append(c, document.createTextNode(t.name));
    $('tracks').append(l);
    if (t.kind === 'hap') {
      const opts = Array.from(t.blocks, ([k, rows]) => [k, rows[0].block + ' ' + rows[0].ps]);
      select('blocks', t.name + ' • block', opts, (k) => {
        t.block = k;
        focusBlock(t);
        render();
      }).value = t.block;
    }
    if (t.bins) {
      select('matrixOptions', t.name, [['0', 'Auto'], ...t.bins.map((b) => [b, fmt(b)])], (v) => {
        t.res = +v;
        render();
      }).value = t.res;
      select(
        'matrixOptions',
        'Normalization',
        ['NONE', 'KR', 'VC', 'VC_SQRT', 'weight'].map((x) => [x, x]),
        (v) => {
          t.norm = v;
          render();
        },
      ).value = t.norm;
    }
  }
}
function bounded(row) {
  return norm(row[0]) === norm(chrom) && row[1] < hi && row[2] > lo;
}
function help() {
  const k = $('kind').value;
  $('units').style.display = ['rna', 'diff', 'chip'].includes(k) ? 'flex' : 'none';
  $('coord').style.display = k === 'hap' ? 'flex' : 'none';
  $('help').textContent =
    k === 'hap'
      ? 'One sample per hapInfo file. Optional columns 5–6: HP1 / HP2 and phase set. Select coordinate convention first.'
      : k === 'contact'
        ? 'Five tab-separated fields: chromosome, bin A start, bin B start, bin width, count. One triangle.'
        : k === 'gene'
          ? 'BED12: one gene or transcript per line with exon sizes and relative starts.'
          : k === 'shade' || k === 'bed'
            ? 'BED3 or BED4. Optional gzip.'
            : 'BigWig or bedGraph. One unit per track. Local imports clear the synthetic demo.';
}
function parseBed(text, k) {
  const rows = [];
  for (const [i, line] of text.split(/\r?\n/).entries()) {
    if (!line.trim() || /^(#|track |browser )/.test(line)) continue;
    const [chr, a, b, v, w] = line.split('\t'),
      contact = k === 'contact';
    if (
      !chr ||
      !a ||
      !b ||
      ![+a, +b].every(Number.isSafeInteger) ||
      +a < 0 ||
      +b < 0 ||
      (contact
        ? !w || !Number.isFinite(+w) || +w < 0 || !Number.isSafeInteger(+v) || +v <= 0 || a % v || b % v
        : +a >= +b)
    )
      throw Error('Check coordinates on line ' + (i + 1));
    if (k === 'gene') {
      const fields = line.split('\t'),
        n = +fields[9],
        strand = fields[5];
      const list = (x) => (x || '').replace(/,$/, '').split(',').map(Number);
      const sizes = list(fields[10]),
        starts = list(fields[11]);
      const exons = starts.map((x, j) => [+a + x, +a + x + sizes[j]]);
      if (
        !v ||
        !['+', '-', '.'].includes(strand) ||
        !n ||
        n !== sizes.length ||
        n !== starts.length ||
        exons.some(
          ([x, y]) => !Number.isSafeInteger(x) || !Number.isSafeInteger(y) || x < +a || y > +b || x >= y,
        )
      )
        throw Error('Invalid BED12 model on line ' + (i + 1));
      rows.push({ chr, start: +a, end: +b, name: v, strand, exons });
    } else if (['bed', 'shade'].includes(k)) rows.push([chr, +a, +b, v || '']);
    else {
      if (!v || !Number.isFinite(+v)) throw Error('Expected a numeric value on line ' + (i + 1));
      rows.push([chr, +a, +b, +v, +w]);
    }
  }
  if (!rows.length) throw Error('Empty data file');
  return rows.sort((a, b) => (a.start ?? a[1]) - (b.start ?? b[1]));
}
async function importFiles(files) {
  try {
    const k = $('kind').value,
      base = +$('base').value,
      unit = $('unit').value.trim() || 'Signal';
    const incoming = [];
    for (const f of files) {
      let rows = [],
        bw;
      if (/\.(hic|mcool|cool)$/i.test(f.name))
        throw Error('Use methyscope studio --hic with this binary matrix.');
      if (/\.(bw|bigwig)$/i.test(f.name)) {
        if (!['meth', 'pct', 'chip', 'rna', 'diff'].includes(k))
          throw Error('Select the quantitative track type before opening a BigWig.');
        bw = new ClientBigWig(f);
        await bw.init();
      } else {
        const text = /\.gz$/i.test(f.name) ? await gunzipFile(f) : await f.text();
        rows = k === 'hap' ? Hap.parse(text, base) : parseBed(text, k);
      }
      incoming.push({ name: f.name, rows, bw });
    }
    if (!incoming.length) return;
    const fresh = source === 'Synthetic demo' || !tracks.length;
    if (fresh) {
      tracks = [];
      manifest = {};
      source = 'Local files';
    }
    for (const [i, f] of incoming.entries()) {
      const t = add(k, f.name, f.rows, { bw: f.bw, unit });
      if (k === 'hap' && i === 0) focusBlock(t);
      else if (fresh && !i && t.rows.length) {
        const first = t.rows[0],
          r = k === 'gene' ? [first.chr, first.start, first.end] : first;
        chrom = r[0];
        lo = Math.max(0, r[1] - 500);
        hi = lo + Math.min(2000000, k === 'contact' ? r[3] * 80 : Math.max(10000, r[2] - lo + 500));
      }
    }
    controls();
    await render();
  } catch (e) {
    msg(e.message, true);
  } finally {
    $('file').value = '';
  }
}

// Geometry is shared by the browser, SVG, print and PNG paths.
const W = 1260,
  L = 222,
  R = 1228,
  P = R - L;
let parts = [],
  y = 0;
const X = (p) => L + (P * (p - lo)) / (hi - lo);
function el(tag, attrs, body = '', tip = '') {
  const a = Object.entries(attrs)
    .map(([k, v]) => k + '="' + esc(v) + '"')
    .join(' ');
  parts.push(
    '<' + tag + ' ' + a + '>' + (tip ? '<title>' + esc(tip) + '</title>' : '') + body + '</' + tag + '>',
  );
}
function text(x, y, str, size = 12, color = ink, anchor = 'start', weight = 400) {
  el(
    'text',
    { x, y, 'font-size': size, fill: color, 'text-anchor': anchor, 'font-weight': weight },
    esc(str),
  );
}
function rect(x, y, w, h, c, tip = '', alpha = 1) {
  if (w > 0 && h > 0) el('rect', { x, y, width: w, height: h, fill: c, opacity: alpha }, '', tip);
}
function line(x1, y1, x2, y2, c, w = 1, dash = 'none') {
  el('line', { x1, y1, x2, y2, stroke: c, 'stroke-width': w, 'stroke-dasharray': dash });
}
function path(d, fill, stroke = 'none', tip = '') {
  el('path', { d, fill, stroke }, '', tip);
}
const cut = (s) => (s.length > 25 ? s.slice(0, 22) + '…' : s);
function label(name, desc, cy, c = ink) {
  text(L - 20, cy - 2, cut(name), 14, c, 'end', 650);
  text(L - 20, cy + 15, cut(desc), 11, muted, 'end');
}
function band(v, negative = false) {
  if (v === null) return missing;
  const b = negative ? [33, 103, 155] : [194, 51, 30];
  return 'rgb(' + b.map((a) => Math.round(249 - (249 - a) * Math.min(1, Math.abs(v)))).join(',') + ')';
}
function axis() {
  line(L, y, R, y, ink);
  for (let i = 0; i <= 6; i++) {
    const x = L + (i * P) / 6;
    line(x, y, x, y + 5, ink);
    text(
      x,
      y + 20,
      fmt(lo + (i * (hi - lo)) / 6),
      12,
      muted,
      i === 6 ? 'end' : i === 0 ? 'start' : 'middle',
    );
  }
  text(L - 20, y + 18, chrom, 13, ink, 'end', 600);
  y += 34;
}
function matrixRows(rows) {
  const kept = rows.filter((r) => norm(r[0]) === norm(chrom));
  if (!kept.length) return null;
  const res = kept[0][3],
    offset = Math.floor(lo / res) * res,
    n = Math.ceil((hi - offset) / res);
  if (n > 240) throw Error('Zoom in to 240 contact bins or fewer.');
  const values = Array.from({ length: n }, () => Array(n).fill(0));
  for (const [, a, b, w, count] of kept) {
    if (w !== res) throw Error('Use a single bin width per matrix');
    const i = (a - offset) / res,
      j = (b - offset) / res;
    if (i >= 0 && j >= 0 && i < n && j < n) values[i][j] = values[j][i] = count;
  }
  return { values, offset, resolution: res, norm: 'raw' };
}
function contact(t) {
  const m = t.matrix || matrixRows(t.rows);
  if (!m || m.offset >= hi || m.offset + m.resolution * m.values.length <= lo) {
    label(t.name, 'No contacts in view', y + 20);
    y += 48;
    return;
  }
  const square = $('shape').value === 'Square',
    r = m.resolution,
    depth = num('depth', 0, 2000000) || hi - lo;
  const f = $('transform').value === 'Linear' ? (x) => x : Math.log1p;
  const max = Math.max(1e-12, ...m.values.map((row) => Math.max(0, ...row.map((x) => x ?? 0))));
  const h = square ? P : Math.min(P / 2, Math.max(116, (P * depth) / (hi - lo) / 2)),
    z = y + h;
  label(t.name, 'Hi-C · ' + fmt(r) + ' bp', y + h / 2 - 12);
  text(L - 20, y + h / 2 + 20, m.norm + ' · ' + $('transform').value, 12, muted, 'end');
  for (let i = 0; i < 12; i++) rect(61 + i * 11, y + h / 2 + 28, 11, 8, band(i / 11));
  text(61, y + h / 2 + 50, '0', 11);
  text(193, y + h / 2 + 50, short(max), 11, ink, 'end');
  const cid = 'contact' + parts.length;
  parts.push(
    '<clipPath id="' +
      cid +
      '"><rect x="' +
      L +
      '" y="' +
      y +
      '" width="' +
      P +
      '" height="' +
      h +
      '"/></clipPath><g clip-path="url(#' +
      cid +
      ')">',
  );
  const step = (P * r) / (hi - lo);
  m.values.forEach((row, i) =>
    row.forEach((v, j) => {
      if ((!square && i > j) || Math.abs(j - i) * r > depth) return;
      const a = m.offset + i * r,
        b = m.offset + j * r,
        col = v == null ? missing : band(f(v) / f(max));
      const tip = fmt(a) + ' × ' + fmt(b) + ' · ' + (v === null ? 'NA' : short(v));
      if (square) rect(X(a), y + X(b) - L, step + 0.12, step + 0.12, col, tip);
      else {
        const x = X((a + b + r) / 2),
          py = z - ((j - i) * step) / 2,
          d = step / 2;
        path(
          'M' + (x - d) + ' ' + py + 'l' + d + ' ' + -d + ' ' + d + ' ' + d + ' ' + -d + ' ' + d + 'Z',
          col,
          'none',
          tip,
        );
      }
    }),
  );
  parts.push('</g>');
  line(L, z, R, z, '#b9c7d4');
  y = z + 18;
}
function signal(t, scales) {
  const dna = ['meth', 'pct'].includes(t.kind),
    h = 54,
    z = y + h;
  const [low, high] = scales.get(t.scale),
    Y = (v) => z - (h * (v - low)) / (high - low),
    zero = Y(0);
  const desc = dna
    ? t.binned
      ? 'Bin mean · %'
      : 'CpG · %'
    : { chip: 'CUT&Tag / ChIP', diff: 'Difference', rna: 'RNA' }[t.kind] + ' · ' + t.unit;
  label(t.name, desc, y + h / 2, t.color);
  line(L, y, L, z, '#a8b6c4');
  line(L, zero, R, zero, '#afbdc8', 0.8);
  text(L - 4, y + 3, short(high), 10, muted, 'end');
  text(L - 4, z + 4, short(low), 10, muted, 'end');
  if (!t.data.length) text(L + 15, y + 32, 'No observations', 12, muted);
  if (dna) {
    for (const [a, b, v] of t.data) {
      const x = X((a + b) / 2);
      if (x < L || x > R) continue;
      if ($('methstyle').value === 'Stems') line(x, z, x, Y(v), t.color, 0.9);
      el('circle', { cx: x, cy: Y(v), r: 2.35, fill: t.color }, '', fmt(a) + ' · ' + short(v) + '%');
    }
  } else {
    let last = null;
    for (const [a, b, v] of t.data) {
      const left = Math.max(L, X(a)),
        right = Math.min(R, X(b)),
        py = Y(v),
        c = v < 0 ? '#427bb1' : t.color;
      if ($('wave').value === 'Area')
        rect(
          left,
          Math.min(py, zero),
          Math.max(0.45, right - left),
          Math.abs(py - zero),
          c,
          fmt(a) + ' · ' + short(v) + ' ' + t.unit,
          0.82,
        );
      else {
        line(left, py, right, py, c, 1.6);
        if (last && last[0] === a) line(left, last[1], left, py, c, 1.1);
      }
      last = [b, py];
    }
  }
  y = z + 19;
}
function intervals(t) {
  const genes = t.kind === 'gene',
    dmr = t.kind === 'dmr';
  const rows = genes
    ? t.rows.filter((g) => (!g.chr || norm(g.chr) === norm(chrom)) && g.end > lo && g.start < hi)
    : dmr
      ? t.rows
      : t.rows.filter(bounded);
  if (!rows.length) {
    label(t.name, 'No intervals', y + 18);
    y += 48;
    return;
  }
  const lanes = [];
  for (const row of rows) {
    const a = Math.max(L, X(genes || dmr ? row.start : row[1])),
      b = Math.min(R, X(genes || dmr ? row.end : row[2]));
    if (b <= a) continue;
    if (genes) {
      const title = cut(row.name) + ' (' + row.strand + ')';
      let i = lanes.findIndex((x) => x + 12 < a);
      if (i < 0) i = lanes.length;
      const tx = Math.min(a, R - title.length * 7),
        cy = y + i * 35 + 21;
      lanes[i] = Math.max(b, tx + title.length * 7);
      text(tx, cy - 10, title, 12, '#a23335', 'start', 650);
      line(a, cy, b, cy, '#a23335', 1.6);
      for (const [s, e] of row.exons || [])
        rect(Math.max(a, X(s)), cy - 5, Math.max(0, Math.min(b, X(e)) - Math.max(a, X(s))), 10, '#a23335');
    } else
      rect(
        a,
        y + 10,
        Math.max(0.8, b - a),
        12,
        dmr ? (row.direction === 'Hyper' ? meth : unmeth) : t.color,
        dmr ? row.direction + ' · ' + row.caller : row[3],
      );
  }
  label(
    t.name,
    genes
      ? 'Genes & exons'
      : dmr
        ? 'Hyper / Hypo'
        : t.kind === 'shade'
          ? rows[0][3] === t.name
            ? 'Highlight'
            : rows[0][3] || 'Highlight'
          : 'Intervals',
    y + 15,
  );
  y += Math.max(1, lanes.length) * 35 + 8;
}
function haplotypes(t) {
  const a = t.analysis;
  if (!a || !a.n) {
    label(t.name, 'No CpGs in window', y + 20);
    y += 55;
    return;
  }
  parts.push('<g data-ordinal="true">');
  const { sites, patterns, stats, ld } = a,
    n = sites.length;
  const width = Math.min(40, P / n),
    origin = L + (P - n * width) / 2,
    c = (i) => origin + (i + 0.5) * width;
  const ps = t.blocks.get(t.block)[0].ps,
    shown = patterns.slice();
  const frac = (r) => r.seq.split('C').length - 1,
    rate = (r) => frac(r) / r.seq.replaceAll('N', '').length;
  if ($('sort').value === 'Abundance') shown.sort((a, b) => b.n - a.n);
  if ($('sort').value === 'Methylation') shown.sort((a, b) => rate(b) - rate(a));
  const limit = Math.min(num('limit', 1, 150), shown.length);
  y += 10;
  line(24, y, W - 24, y, '#dbe4e9');
  y += 25;
  text(24, y, t.name.length > 22 ? t.name.slice(0, 19) + '…' : t.name, 14, ink, 'start', 650);
  text(
    L,
    y,
    cut(t.blocks.get(t.block)[0].block) +
      (ps ? ' · ' + cut(ps) : '') +
      '    /    ' +
      fmt(a.n) +
      ' molecules    /    ' +
      limit +
      ' of ' +
      shown.length +
      ' patterns',
    13,
    ink,
    'start',
    600,
  );
  for (const [i, [color, name]] of [
    [meth, 'Methylated'],
    [unmeth, 'Unmethylated'],
    [missing, 'Missing'],
  ].entries()) {
    const x = 865 + 130 * i;
    rect(x, y - 10, 10, 10, color);
    text(x + 15, y, name, 11, muted);
  }
  y += 16;
  for (const [i, p] of sites.entries()) {
    line(X(p), y, c(i), y + 36, '#bccbd4', 0.85);
    if (i % Math.ceil(75 / width) === 0) text(c(i), y + 50, fmt(p), 10, muted, 'middle');
  }
  y += 59;
  text(L - 20, y - 9, 'Phase     × count', 12, muted, 'end', 600);
  for (const r of shown.slice(0, limit)) {
    text(
      L - 92,
      y + 12,
      r.hp,
      12,
      r.hp === 'HP1' ? '#126c75' : r.hp === 'HP2' ? '#8453a7' : muted,
      'end',
      600,
    );
    text(L - 20, y + 12, '× ' + fmt(r.n), 12, ink, 'end');
    [...r.seq].forEach((v, i) => {
      const color = v === 'C' ? meth : v === 'T' ? unmeth : missing,
        tip = fmt(sites[i]) + ' · ' + v + ' · ' + r.hp + ' × ' + r.n;
      if ($('style').value === 'Tiles') rect(c(i) - width / 2 + 0.6, y, width - 1.2, 14, color, tip);
      else el('circle', { cx: c(i), cy: y + 7, r: Math.min(6.5, width * 0.46), fill: color }, '', tip);
    });
    y += 16;
  }
  y += 12;
  label('Pooled CpGs', 'Methylated fraction', y + 15);
  stats.forEach((s, i) => {
    const h = s.cov ? (32 * s.met) / s.cov : 0;
    rect(
      c(i) - width * 0.39,
      y,
      width * 0.78,
      32,
      s.cov ? unmeth : missing,
      fmt(s.pos) + ' · ' + s.met + '/' + s.cov,
    );
    rect(c(i) - width * 0.39, y + 32 - h, width * 0.78, h, meth, fmt(s.pos) + ' · ' + s.met + '/' + s.cov);
  });
  y += 53;
  if ($('asm').checked) {
    if (a.tests) {
      label('ASM · HP1 − HP2', 'Δβ · −1 to +1', y + 29);
      line(origin, y + 30, origin + width * n, y + 30, '#acbdc7');
      stats.forEach((s, i) => {
        const tip = fmt(s.pos) + ' · HP1 ' + s.a + '/' + (s.a + s.b) + ' · HP2 ' + s.c + '/' + (s.c + s.d);
        if (s.p === null) {
          rect(c(i) - width * 0.3, y + 28, width * 0.6, 4, missing, tip + ' · NA');
          return;
        }
        const h = 28 * s.delta;
        rect(
          c(i) - width * 0.31,
          Math.min(y + 30, y + 30 - h),
          width * 0.62,
          Math.max(0.5, Math.abs(h)),
          h >= 0 ? meth : unmeth,
          tip + ' · Δβ ' + short(s.delta) + ' · q ' + short(s.q),
        );
        if (s.q < 0.05) text(c(i), y - 1, '*', 13, ink, 'middle', 700);
      });
      y += 74;
      text(
        L,
        y,
        '* BH q < 0.05   /   Two-sided Fisher test   /   ' +
          a.tests +
          ' CpGs tested in this block and window',
        12,
        muted,
      );
      y += 19;
    } else {
      text(
        L,
        y,
        'ASM unavailable · requires HP1 and HP2 in one phase set with sufficient coverage.',
        13,
        muted,
      );
      y += 20;
    }
  }
  if ($('ld').checked && n >= 2) {
    const d = Math.min(24, 460 / n),
      x0 = L + (P - d * n) / 2;
    y += 12;
    label('CpG linkage', 'Signed r² · pooled', y + 21);
    for (const [i, v] of [-1, -0.5, 0, 0.5, 1].entries()) rect(73 + i * 25, y + 48, 25, 10, band(v, v < 0));
    text(73, y + 75, '−1', 11);
    text(135, y + 75, '0', 11, ink, 'middle');
    text(198, y + 75, '+1', 11, ink, 'end');
    text(198, y + 98, 'Grey = unavailable', 11, muted, 'end');
    for (const { i, j, n: count, value: v } of ld) {
      const color = band(v, v < 0),
        tip =
          fmt(sites[i]) + ' × ' + fmt(sites[j]) + ' · n=' + count + ' · ' + (v === null ? 'NA' : short(v));
      rect(x0 + i * d, y + j * d, d - 0.25, d - 0.25, color, tip);
      rect(x0 + j * d, y + i * d, d - 0.25, d - 0.25, color, tip);
    }
    for (let i = 0; i < n; i++) {
      rect(x0 + i * d, y + i * d, d - 0.25, d - 0.25, '#f5f6f6');
      if (i % Math.ceil(68 / d) === 0) {
        text(x0 + (i + 0.5) * d, y - 6, fmt(sites[i]), 10, muted, 'middle');
        text(x0 - 8, y + (i + 0.5) * d + 3, fmt(sites[i]), 10, muted, 'end');
      }
    }
    y += Math.max(110, n * d) + 24;
  }
  parts.push('</g>');
  table.push({ name: t.name, block: t.blocks.get(t.block)[0].block, ps, analysis: a });
}

async function render() {
  const token = ++stamp;
  ready = false;
  $('locus').value = locus();
  $('sheet').replaceChildren();
  msg('Reading tracks…');
  try {
    const visible = tracks.filter((t) => t.show).map((t) => ({ ...t }));
    const params = { chrom, start: lo, end: hi };
    const ids = (k) =>
      visible
        .map((t) => t[k])
        .filter(Boolean)
        .join(',');
    const project =
      manifest.mode === 'server'
        ? await get('region', { ...params, samples: ids('sid'), contrasts: ids('cid'), bins: 550 })
        : null;
    if (token !== stamp) return;
    const scales = new Map();
    for (const t of visible) {
      if (t.kind === 'contact') {
        if (t.id !== undefined) {
          try {
            t.matrix = await get('matrix', { ...params, id: t.id, resolution: t.res, norm: t.norm });
          } catch (e) {
            t.error = e.message;
          }
        }
      } else if (t.kind === 'hap') {
        const rows = t.blocks.get(t.block);
        if (norm(rows[0].chr) === norm(chrom))
          t.analysis = Hap.analyze(rows, lo, hi, num('minhp', 1), num('pairs', 2));
      } else if (t.remote) t.rows = project.genes;
      else if (t.cid)
        t.rows = Object.entries(project.contrasts[t.cid] || {}).flatMap(([caller, rs]) =>
          rs.map((r) => ({ ...r, caller })),
        );
      else if (['pct', 'meth', 'rna', 'chip', 'diff'].includes(t.kind)) {
        if (t.sid) {
          const m = project.samples[t.sid].methylation;
          t.binned = m.mode === 'binned';
          t.data = (m.points || m.bins || [])
            .filter((r) => Number.isFinite(r[1]))
            .map(([p, v]) => [p, p + 1, v]);
        } else {
          const raw = t.bw
            ? await t.bw.intervals(chrom, lo, hi)
            : t.rows.filter(bounded).map((r) => r.slice(1, 4));
          if (raw.length > 20000) throw Error('Zoom in to display up to 20,000 measurements per track.');
          t.data = raw
            .filter((r) => Number.isFinite(r[2]))
            .map(([s, e, v]) => [s, e, t.kind === 'meth' ? v * 100 : v]);
        }
        const dna = ['meth', 'pct'].includes(t.kind);
        t.scale = $('shared').checked ? t.kind + ' ' + t.unit : t;
        let [a, b] = scales.get(t.scale) || [0, 0];
        for (const [, , v] of t.data) {
          a = Math.min(a, v);
          b = Math.max(b, v);
        }
        if (dna && (a < 0 || b > 100)) throw Error('Check fraction vs percent for ' + t.name);
        scales.set(t.scale, dna ? [0, 100] : [a, b]);
      }
      if (token !== stamp) return;
    }
    for (const [k, [a, b]] of scales) if (a === b) scales.set(k, [0, 1]);
    parts = [];
    table = [];
    y = 37;
    text(24, y, 'MethyScope', 21, ink, 'start', 700);
    text(L, y, chrom + ' : ' + fmt(lo) + ' – ' + fmt(hi), 21, ink, 'start', 650);
    text(R, y, source, 14, muted, 'end', 600);
    y += 26;
    text(L, y, 'Genomic coordinates  /  0-based, half-open', 12, muted);
    const bar = 10 ** Math.floor(Math.log10((hi - lo) / 4));
    line(R - X(lo + bar) + L, y - 4, R, y - 4, ink, 3);
    text(R - X(lo + bar) + L - 10, y, bar >= 1000 ? bar / 1000 + ' kb' : bar + ' bp', 12, ink, 'end');
    y += 22;
    for (const t of visible.filter((t) => t.kind === 'contact')) {
      if (t.error) {
        label(t.name, 'Hi-C unavailable', y + 18);
        text(L, y + 20, t.error.slice(0, 110), 13, '#a33c2a');
        y += 46;
      } else contact(t);
    }
    axis();
    const shades = visible.filter((t) => t.kind === 'shade');
    function backdrop(h) {
      for (const t of shades)
        for (const row of t.rows.filter(bounded)) {
          const a = Math.max(L, X(row[1])),
            b = Math.min(R, X(row[2]));
          rect(a, y, b - a, h, t.color, row[3] || t.name, 0.17);
        }
    }
    for (const t of visible.filter((t) => !['contact', 'gene'].includes(t.kind))) {
      if (t.kind === 'hap') haplotypes(t);
      else if (t.data) {
        backdrop(54);
        signal(t, scales);
      } else intervals(t);
    }
    for (const t of visible.filter((t) => t.kind === 'gene')) intervals(t);
    y += 5;
    axis();
    text(24, y + 4, 'MethyScope   /   Track Studio', 11, muted);
    text(R, y + 4, source + '     ·     ' + locus(), 11, muted, 'end');
    y += 25;
    $('sheet').innerHTML =
      '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' +
      W +
      ' ' +
      y +
      '" font-family="Arial, sans-serif"><rect width="100%" height="100%" fill="white"/>' +
      parts.join('') +
      '</svg>';
    ready = true;
    msg(
      visible.length
        ? visible.length +
            ' tracks  ·  ' +
            fmt(hi - lo) +
            ' bp  ·  ' +
            (table.length
              ? table.reduce((s, t) => s + t.analysis.tests, 0) + ' CpGs tested for ASM'
              : 'No haplotype calls in view')
        : 'Add local data or select a track.',
    );
  } catch (e) {
    if (token === stamp) msg(e.message, true);
  }
}
function download(blob, ext) {
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = 'MethyScope_' + chrom + '_' + lo + '_' + hi + '.' + ext;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 30000);
}
function figure() {
  const svg = $('sheet').firstElementChild.cloneNode(true);
  svg.setAttribute('width', W);
  svg.setAttribute('height', y);
  return new Blob([new XMLSerializer().serializeToString(svg)], { type: 'image/svg+xml;charset=utf-8' });
}
$('svg').onclick = () => {
  if (ready) download(figure(), 'svg');
};
$('print').onclick = () => {
  if (ready) window.print();
};
$('png').onclick = async () => {
  if (!ready) return;
  const token = stamp,
    url = URL.createObjectURL(figure());
  try {
    const img = new Image();
    img.src = url;
    await img.decode();
    if (token !== stamp) return;
    const c = document.createElement('canvas'),
      scale = Math.min(3, 16000 / y, Math.sqrt(40000000 / (W * y)));
    c.width = Math.round(W * scale);
    c.height = Math.round(y * scale);
    c.getContext('2d').drawImage(img, 0, 0, c.width, c.height);
    const blob = await new Promise((resolve) => c.toBlob(resolve));
    if (!blob) throw Error('Canvas too large. Use SVG.');
    if (token === stamp) download(blob, 'png');
  } catch (e) {
    msg(e.message, true);
  } finally {
    URL.revokeObjectURL(url);
  }
};
$('stats').onclick = () => {
  if (!ready || !table.length) return msg('Add a hapInfo file and select a covered interval.', true);
  const header =
    'track block phase_set window kind pos0 pos2_0 n met HP1_C HP1_T HP2_C HP2_T delta_beta p q signed_r2 hp pattern CpG_positions0 minHP minPairs'.split(
      ' ',
    );
  const lines = [header.join('\t')];
  for (const { name, block, ps, analysis: a } of table) {
    function row(obj) {
      const r = {
        track: name,
        block,
        phase_set: ps,
        window: locus(),
        minHP: num('minhp', 1),
        minPairs: num('pairs', 2),
        ...obj,
      };
      lines.push(
        header
          .map((k) =>
            typeof r[k] === 'string'
              ? r[k].replace(/[\t\r\n]/g, ' ').replace(/^[=+@-]/, "'$&")
              : (r[k] ?? ''),
          )
          .join('\t'),
      );
    }
    for (const s of a.stats)
      row({
        kind: 'site',
        pos0: s.pos,
        n: s.cov,
        met: s.met,
        HP1_C: s.a,
        HP1_T: s.b,
        HP2_C: s.c,
        HP2_T: s.d,
        delta_beta: s.delta,
        p: s.p,
        q: s.q,
      });
    for (const r of a.ld)
      row({ kind: 'pair', pos0: a.sites[r.i], pos2_0: a.sites[r.j], n: r.n, signed_r2: r.value });
    for (const r of a.patterns)
      row({ kind: 'pattern', n: r.n, hp: r.hp, pattern: r.seq, CpG_positions0: a.sites.join(',') });
  }
  download(new Blob([lines.join('\n') + '\n'], { type: 'text/tab-separated-values' }), 'tsv');
};
function go(str) {
  try {
    setLocus(str.trim());
    render();
  } catch (e) {
    msg(e.message, true);
  }
}
$('go').onclick = async () => {
  const value = $('locus').value.trim();
  if (value.includes(':') || !value) return go(value);
  try {
    const eq = (g) => g.name.toLowerCase() === value.toLowerCase();
    const hits = tracks.filter((t) => t.kind === 'gene' && !t.remote).flatMap((t) => t.rows.filter(eq));
    if (manifest.mode === 'server') hits.push(...(await get('search', { q: value })).results.filter(eq));
    if (!hits.length) throw Error('No exact gene match. Use chrom:start-end or import a BED12 track.');
    const g = hits[0];
    if (hits.some((h) => norm(h.chr || h.chrom) !== norm(g.chr || g.chrom)))
      throw Error('Several chromosomes matched. Specify coordinates.');
    go(
      (g.chr || g.chrom) +
        ':' +
        Math.max(0, Math.min(...hits.map((h) => h.start)) - 5000) +
        '-' +
        (Math.max(...hits.map((h) => h.end)) + 5000),
    );
  } catch (e) {
    msg(e.message, true);
  }
};
$('locus').onkeydown = (e) => {
  if (e.key === 'Enter') $('go').click();
};
for (const [id, shift, factor] of [
  ['left', -0.4, 1],
  ['right', 0.4, 1],
  ['zin', 0, 0.5],
  ['zout', 0, 2],
]) {
  $(id).onclick = () => {
    const w = clip(Math.round((hi - lo) * factor), 10, 2000000);
    const a = Math.max(0, Math.round((lo + hi - w) / 2 + (hi - lo) * shift));
    go(chrom + ':' + a + '-' + (a + w));
  };
}
let drag = null;
function mouse(e) {
  const box = $('sheet').firstElementChild.getBoundingClientRect();
  return lo + ((hi - lo) * (((e.clientX - box.left) * W) / box.width - L)) / P;
}
$('sheet').onpointerdown = (e) => {
  if (!ready || e.button !== 0 || e.pointerType === 'touch') return;
  const p = mouse(e);
  if (p < lo || p > hi || e.target.closest('[data-ordinal]')) return;
  e.preventDefault();
  drag = p;
  $('sheet').setPointerCapture(e.pointerId);
};
$('sheet').onpointerup = (e) => {
  const p = drag;
  drag = null;
  if (!ready || p === null) return;
  const q = clip(mouse(e), lo, hi);
  if (Math.abs(q - p) > Math.max(2, (hi - lo) * 0.01))
    go(chrom + ':' + Math.floor(Math.min(p, q)) + '-' + Math.ceil(Math.max(p, q)));
};
$('sheet').onpointercancel = () => {
  drag = null;
};
$('kind').onchange = help;
$('file').onchange = (e) => importFiles(e.target.files);
$('demo').onclick = example;
$('reset').onclick = init;
for (const id of [
  'style',
  'sort',
  'limit',
  'ld',
  'pairs',
  'asm',
  'minhp',
  'shape',
  'transform',
  'depth',
  'wave',
  'methstyle',
  'shared',
])
  $(id).onchange = render;
help();
init();
