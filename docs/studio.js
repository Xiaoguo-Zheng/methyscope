'use strict';
const $ = (id) => document.getElementById(id);
const esc = (s) =>
  String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
const fmt = (x) => Math.round(x).toLocaleString('en-US'),
  short = (x) => String(+x.toPrecision(3));
const clip = (x, a, b) => Math.max(a, Math.min(b, x));
const colors = ['#0072b2', '#d65d00', '#42536c', '#009b73', '#d96da4', '#8151ea', '#64748b', '#92a2ba'];
function colorFor(kind, name, index) {
  if (kind === 'shade')
    return /dmr/i.test(name) ? '#e8a32d' : /enhancer/i.test(name) ? '#549ce4' : '#9caec9';
  if (kind === 'diff') return colors[1];
  const key = name.toLowerCase().replace(/[^a-z0-9]/g, '');
  const entries = [
    ['h3k27me3', 5],
    ['h3k4me3', 2],
    ['p6ko', 0],
    ['p6oe', 1],
    ['d1ko', 3],
    ['3abko', 4],
    ['escwt', 7],
    ['epilcwt', 2],
    ['dnmtwt', 2],
    ['e65epi', 6],
    ['epz', 5],
    ['wt', 2],
  ];
  const match = entries.find(([tag]) => key.includes(tag));
  return colors[match ? match[1] : index % colors.length];
}
function resetLabels() {
  $('promoters').checked = false;
  for (const id of ['heading', 'subtitle', 'guides']) $(id).value = '';
}
function fitText(x, cy, s, maxWidth, size, color, anchor = 'start', weight = 700) {
  const context = (fitText.ctx ||= document.createElement('canvas').getContext('2d'));
  context.font = weight + ' ' + size + 'px Arial, sans-serif';
  let str = String(s);
  if (context.measureText(str).width > maxWidth) {
    while (str.length > 1 && context.measureText(str + '…').width > maxWidth) str = str.slice(0, -1);
    str += '…';
  }
  el(
    'text',
    { x, y: cy, 'font-size': size, fill: color, 'text-anchor': anchor, 'font-weight': weight },
    esc(str),
    str === s ? '' : s,
  );
}
const meth = '#cf573e',
  unmeth = '#246ca0',
  missing = '#e5ebee',
  ink = '#10192e',
  muted = '#4d5f7e';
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
  let t = {
    kind,
    name,
    rows,
    show: true,
    color: colorFor(kind, name, tracks.filter((t) => t.kind === kind).length),
    ...attrs,
  };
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
  resetLabels();
  $('guides').value = 'chr7:129000';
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
  add('shade', 'Promoter', [['chr7', 111000, 116000, 'Promoter']], { color: '#9caec9' });
  add('shade', 'DMR', [['chr7', 121000, 123000, 'DMR']], { color: '#efaa36' });
  const cases = ['ESC WT', 'EpiLC WT', 'EpiLC P6KO', 'EpiLC P6OE', 'EpiLC D1KO', 'EpiLC 3abKO'];
  const chip = (x) =>
    5.6 * gauss(x, 16, 2.1) + 2 * gauss(x, 18.4, 1) + 1.5 * gauss(x, 26.5, 2) + 2 * gauss(x, 30, 0.8);
  const coverage = (kind, name, unit, f, attrs = {}) =>
    add(
      kind,
      name,
      make(500, (i) => ['chr7', 100000 + i * 80, 100080 + i * 80, f(i * 0.08)]),
      { unit, ...attrs },
    );
  const ripple = (x) => 1 + 0.055 * Math.sin(3.6 * x) + 0.038 * Math.cos(7 * x) + 0.025 * Math.sin(11 * x);
  coverage(
    'chip',
    'ESC H3K4me3',
    'ChIP',
    (x) =>
      ripple(x) *
      (2 * gauss(x, 16.2, 0.7) + 0.65 * gauss(x, 15, 3) + 0.25 * gauss(x, 29, 4) + 0.12 * rnd()),
    { group: 'K4' },
  );
  coverage(
    'chip',
    'ESC H3K27me3',
    'ChIP',
    (x) =>
      ripple(x) * (1.9 * gauss(x, 7, 4) + 0.95 * gauss(x, 16, 1) + 0.5 * gauss(x, 31, 6) + 0.16 * rnd()),
    { group: 'K27' },
  );
  const ko = (x) => ripple(x) * (0.62 * chip(x) + 2.3 * gauss(x, 22, 0.9));
  const oe = (x) => ripple(x) * (1.25 * chip(x) + 1.8 * gauss(x, 33, 2));
  for (const [name, f] of [
    ['EpiLC P6KO', ko],
    ['EpiLC P6OE', oe],
    ['EpiLC DnmtWT', (x) => 0.33 * chip(x) * ripple(x)],
    ['EpiLC D1KO', (x) => 0.07 * chip(x)],
    ['EpiLC 3abKO', (x) => 0.15 * chip(x)],
    ['E6.5 Epi', (x) => 0.67 * chip(x) * ripple(x) * (0.72 + rnd() * 0.55)],
  ]) {
    coverage('chip', 'H3R2 ' + name, 'CPM', f);
  }
  coverage('diff', 'ΔH3R2', 'P6OE − P6KO', (x) => oe(x) - ko(x));
  for (const [k, name] of cases.entries()) {
    add(
      'pct',
      'DNAm ' + name,
      make(275, (i) => {
        const x = i * 0.145 + 0.04 * rnd(),
          p = 100000 + Math.floor(x * 1000);
        const m = [0.29, 0.13, 1, 0.6, 0.18, 0.37][k];
        return [
          'chr7',
          p,
          p + 1,
          clip(
            m *
              (23 + 45 * gauss(x, 16, 3.5) + 50 * gauss(x, 30, 5)) *
              (0.18 + 1.3 * rnd()) *
              (1 - 0.95 * gauss(x, 13.3, 1.5)),
            0,
            100,
          ),
        ];
      }).filter((r) => r[1] > 111000 || rnd() < 0.08),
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
  for (const [i, name] of ['EpiLC P6KO', 'EpiLC P6OE', 'EpiLC DnmtWT', 'EpiLC 3abKO'].entries()) {
    coverage(
      'rna',
      'RNA ' + name,
      'CPM',
      (x) =>
        ripple(x) *
        [0.42, 1, 0.75, 0.62][i] *
        [16.5, 21, 24, 29, 32].reduce(
          (s, c, j) => s + [1.5, 0.8, 0.25, 2, 0.65][j] * gauss(x, c, j === 3 ? 0.33 : 0.66),
          0,
        ),
    );
  }
  add('gene', 'Reference', [
    {
      chr: 'chr7',
      start: 102000,
      end: 109000,
      name: 'Demo B',
      strand: '-',
      exons: [
        [102000, 102700],
        [105000, 105300],
        [108300, 109000],
      ],
    },
    {
      chr: 'chr7',
      start: 116000,
      end: 134000,
      name: 'Demo gene',
      strand: '+',
      exons: [
        [116000, 117500],
        [120400, 121600],
        [123750, 124250],
        [128700, 129300],
        [131600, 132400],
        [133400, 134000],
      ],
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
    resetLabels();
    manifest = m;
    source = m.mode === 'server' ? 'Project · ' + m.genome : 'Local files';
    setLocus(m.default_locus || 'chr7:100000-140000');
    for (const [id, mat] of (m.matrices || []).entries())
      add('contact', mat.name, [], { id, res: 0, norm: 'NONE', bins: mat.resolutions });
    for (const [i, s] of (m.samples || []).entries()) add('pct', s.id, [], { sid: s.id, show: i < 4 });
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
    const name = document.createElement('span');
    name.textContent = t.name;
    l.append(c, name);
    if (['chip', 'rna', 'pct', 'meth', 'diff', 'shade', 'bed'].includes(t.kind)) {
      const picker = document.createElement('input');
      picker.type = 'color';
      picker.value = t.color;
      picker.title = 'Color: ' + t.name;
      picker.onchange = () => {
        t.color = picker.value;
        render();
      };
      l.append(picker);
    }
    if (['hap', 'contact'].includes(t.kind)) l.className = 'detail-only';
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
    if (k === 'contact' || k === 'hap') $('layout').value = 'all';
    const fresh = source === 'Synthetic demo' || !tracks.length;
    if (fresh) {
      tracks = [];
      manifest = {};
      resetLabels();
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
  fitText(L - 49, cy - 2, name, L - 60, 15, c, 'end', 700);
  fitText(L - 49, cy + 14, desc, L - 60, 14, c, 'end', 700);
}
function band(v, negative = false) {
  if (v === null) return missing;
  const b = negative ? [33, 103, 155] : [194, 51, 30];
  return 'rgb(' + b.map((a) => Math.round(249 - (249 - a) * Math.min(1, Math.abs(v)))).join(',') + ')';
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
const H = 46,
  GAP = 13;
function signal(t, scales) {
  const dna = ['meth', 'pct'].includes(t.kind),
    diff = t.kind === 'diff',
    z = y + H;
  const [low, high] = scales.get(t.scale),
    Y = (v) => z - (H * (v - low)) / (high - low),
    zero = Y(0);
  const desc = dna ? (t.binned ? 'Bin mean, β%' : 'β%') : t.unit;
  const clean = t.name.replace(/\.(gz|bw|bigwig|bedgraph)$/i, '');
  const title = dna && !/^DNAm/i.test(clean) ? 'DNAm ' + clean : clean;
  label(title, '(' + desc + ')', y + H / 2, diff ? ink : t.color);
  line(L, y, L, z, '#465772', 1);
  line(L, zero, R, zero, diff ? '#92a2bb' : '#dce3ed', diff ? 1.25 : 0.65);
  const marks = dna ? [0, 50, 100] : diff ? [low, 0, high] : [low, high];
  for (const v of marks) {
    line(L - 5, Y(v), L, Y(v), '#44546a');
    text(L - 8, Y(v) + 4, short(v), 12, '#324461', 'end');
  }
  if (!t.data.length) text(L + 15, y + 29, 'No observations', 12, muted);
  if (dna) {
    for (const [a, b, v] of t.data) {
      const x = X((a + b) / 2);
      if (x < L || x > R) continue;
      if ($('methstyle').value === 'Stems') line(x, z, x, Y(v), t.color, 1.05);
      el('circle', { cx: x, cy: Y(v), r: 2.25, fill: t.color }, '', fmt(a) + ' · ' + short(v) + '%');
    }
  } else {
    // Only join adjacent bins. Preserve true gaps, signs and original sample values.
    let run = [],
      last = null,
      colour;
    const area = $('wave').value === 'Area';
    function flush() {
      if (!run.length) return;
      const start = run[0][0],
        end = run[run.length - 1][1];
      const d =
        'M' +
        start +
        ' ' +
        run[0][2] +
        run.map(([a, b, v]) => 'L' + (a + b) / 2 + ' ' + v).join('') +
        'L' +
        end +
        ' ' +
        run[run.length - 1][2];
      if (area)
        el('path', { d: d + 'V' + zero + 'H' + start + 'Z', fill: colour, opacity: diff ? 0.77 : 0.61 });
      el('path', {
        d,
        fill: 'none',
        stroke: colour,
        'stroke-width': area ? 0.75 : 1.5,
        'stroke-linejoin': 'round',
        opacity: area ? 0.72 : 1,
      });
      run = [];
    }
    for (const [a, b, v] of t.data) {
      const c = v < 0 ? '#0072b2' : t.color;
      if (a !== last || c !== colour) flush();
      run.push([Math.max(L, X(a)), Math.min(R, X(b)), Y(v)]);
      last = b;
      colour = c;
    }
    flush();
    for (const [a, b, v] of t.data) {
      const x = Math.max(L, X(a)),
        end = Math.min(R, X(b));
      rect(x, y, end - x, H, 'transparent', fmt(a) + ' – ' + fmt(b) + ' · ' + short(v) + ' ' + t.unit);
    }
  }
  y = z + GAP;
}
function intervals(t) {
  const dmr = t.kind === 'dmr',
    rows = dmr ? t.rows : t.rows.filter(bounded);
  if (!rows.length) {
    label(t.name, 'No intervals', y + 18);
    y += 48;
    return;
  }
  for (const row of rows) {
    const a = Math.max(L, X(dmr ? row.start : row[1])),
      b = Math.min(R, X(dmr ? row.end : row[2]));
    if (b > a)
      rect(
        a,
        y + 10,
        Math.max(0.8, b - a),
        12,
        dmr ? (row.direction === 'Hyper' ? meth : unmeth) : t.color,
        dmr ? row.direction + ' · ' + row.caller : row[3],
      );
  }
  label(t.name, dmr ? 'Hyper / Hypo' : 'Intervals', y + 15, dmr ? ink : t.color);
  y += 43;
}
function niceStep(target) {
  const unit = 10 ** Math.floor(Math.log10(Math.max(1, target)));
  return ([1, 2, 5, 10].find((n) => unit * n >= target) || 10) * unit;
}
function axis() {
  line(L, y, R, y, ink, 1.35);
  const step = niceStep((hi - lo) / 8);
  for (let pos = Math.ceil(lo / step) * step; pos <= hi; pos += step) {
    const x = X(pos);
    line(x, y, x, y + 8, ink, 1.2);
    text(x, y + 28, fmt(pos), 14, '#30405d', x > R - 45 ? 'end' : x < L + 45 ? 'start' : 'middle');
  }
  text(L - 48, y + 28, chrom + ' (bp)', 14, ink, 'end', 700);
  y += 51;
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
    const locusOnly = $('layout').value === 'locus';
    document.body.classList.toggle('locus-only', locusOnly);
    const visible = tracks
      .filter((t) => t.show && (!locusOnly || !['hap', 'contact'].includes(t.kind)))
      .map((t) => ({ ...t }));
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
        t.scale = $('shared').checked ? t.kind + ' ' + t.unit + ' ' + (t.group || '') : t;
        let [a, b] = scales.get(t.scale) || [0, 0];
        for (const [, , v] of t.data) {
          a = Math.min(a, v);
          b = Math.max(b, v);
        }
        if (dna && (a < 0 || b > 100)) throw Error('Check fraction vs percent for ' + t.name);
        const extent = Math.max(Math.abs(a), Math.abs(b));
        scales.set(t.scale, dna ? [0, 100] : t.kind === 'diff' ? [-extent, extent] : [a, b]);
      }
      if (token !== stamp) return;
    }
    for (const [k, [a, b]] of scales)
      if (a === b) scales.set(k, [String(k).startsWith('diff ') || k.kind === 'diff' ? -1 : 0, 1]);
    parts = [];
    table = [];
    const shades = visible
      .filter((t) => t.kind === 'shade')
      .map((t) => ({ ...t, rows: t.rows.filter(bounded) }))
      .filter((t) => t.rows.length);
    const guides = $('guides')
      .value.split(',')
      .map((s) => s.trim())
      .filter(Boolean)
      .map((s) => {
        const m = s.match(/^([\w.-]+):(\d+)$/);
        if (!m) throw Error('Use chr7:125000, chr7:127000 for vertical guides.');
        return norm(m[1]) === norm(chrom) ? +m[2] : null;
      })
      .filter((x) => x !== null && x >= lo && x < hi);
    const geneTracks = visible.filter((t) => t.kind === 'gene');
    if ($('promoters').checked) {
      const windows = geneTracks
        .flatMap((t) =>
          t.rows.filter((g) => (!g.chr || norm(g.chr) === norm(chrom)) && g.end > lo && g.start < hi),
        )
        .map((g) => GeneRef.promoter(g))
        .filter(Boolean)
        .filter(([a, b]) => a < hi && b > lo)
        .sort((a, b) => a[0] - b[0]);
      const merged = [];
      for (const [a, b] of windows) {
        const prev = merged[merged.length - 1];
        if (prev && prev[2] >= a) prev[2] = Math.max(prev[2], b);
        else merged.push([chrom, a, b, 'Promoter · 2 kb']);
      }
      if (merged.length) shades.unshift({ name: 'Promoter · 2 kb', color: '#9caec9', rows: merged });
    }
    const refNames = geneTracks.flatMap((t) =>
      t.rows
        .filter((g) => (!g.chr || norm(g.chr) === norm(chrom)) && g.end > lo && g.start < hi)
        .map((g) => g.name),
    );
    const title =
      $('heading').value.trim() ||
      (refNames.length === 1 ? refNames[0] + '   |   ' : '') +
        chrom +
        ':' +
        fmt(lo) +
        '–' +
        fmt(hi) +
        '    |    ' +
        source;
    const subtitle =
      $('subtitle').value.trim() ||
      [
        ...new Set(
          visible
            .map(
              (t) =>
                ({
                  chip: 'ChIP / CUT&Tag',
                  diff: 'Differential signal',
                  pct: 'DNA methylation',
                  meth: 'DNA methylation',
                  rna: 'RNA-seq',
                  hap: 'CpG haplotypes',
                  contact: 'Hi-C',
                  dmr: 'DMRs',
                  gene: 'Reference genes',
                  bed: 'Intervals',
                })[t.kind],
            )
            .filter(Boolean),
        ),
      ].join('     |     ');
    y = 34;
    fitText(W / 2, y, title, W - 80, 18, ink, 'middle');
    if (subtitle) {
      y += 23;
      fitText(W / 2, y, subtitle, W - 80, 16, ink, 'middle');
    }
    y += 26;
    if (shades.length || guides.length) {
      const keys = shades.map((t) => ({ color: t.color, title: cut(t.rows[0][3] || t.name) }));
      if (guides.length) keys.push({ title: 'Guide', dash: true });
      for (let i = 0; i < keys.length; i += 5) {
        const row = keys.slice(i, i + 5);
        const widths = row.map((k) => Math.min(224, 55 + k.title.length * 7));
        let x = (W - widths.reduce((s, n) => s + n, 0)) / 2;
        row.forEach((k, j) => {
          if (k.dash) line(x, y - 4, x + 22, y - 4, '#60728b', 1.45, '4 3');
          else rect(x, y - 13, 20, 12, k.color, '', 0.48);
          fitText(x + 27, y - 2, k.title, widths[j] - 35, 13, muted, 'start', 500);
          x += widths[j];
        });
        y += 21;
      }
    }
    const bar = Math.min(hi - lo, niceStep((hi - lo) / 10)),
      xBar = R - 22;
    const context =
      ($('heading').value.trim() ? source + '   ·   ' + locus() + '   ·   ' : '') +
      '0-based, half-open   ·   ' +
      (geneTracks.length
        ? 'Gene arrows show transcription direction   ·   (.) unknown strand'
        : 'Genomic coordinates');
    text(L, y + 9, context, 12.5, muted);
    line(xBar - (bar * P) / (hi - lo), y + 5, xBar, y + 5, ink, 4);
    text(
      xBar - (bar * P) / (hi - lo) - 12,
      y + 10,
      bar >= 1000 ? bar / 1000 + ' kb' : bar + ' bp',
      14,
      ink,
      'end',
      600,
    );
    y += 29;
    for (const t of visible.filter((t) => t.kind === 'contact')) {
      if (t.error) {
        label(t.name, 'Hi-C unavailable', y + 18);
        text(L, y + 20, t.error.slice(0, 110), 13, '#a33c2a');
        y += 46;
      } else contact(t);
    }
    function backdrop(height) {
      for (const t of shades)
        for (const row of t.rows) {
          const a = Math.max(L, X(row[1])),
            b = Math.min(R, X(row[2]));
          rect(a, y, b - a, height, t.color, row[3] || t.name, 0.155);
        }
      for (const pos of guides) line(X(pos), y, X(pos), y + height, '#687d97', 1.2, '4 3');
    }
    const regular = visible.filter((t) => !['gene', 'shade', 'contact'].includes(t.kind));
    if (!regular.length && !geneTracks.length) for (const t of shades) intervals(t);
    for (const t of regular) {
      if (t.kind === 'hap') haplotypes(t);
      else if (t.data) {
        backdrop(H);
        signal(t, scales);
      } else {
        backdrop(32);
        intervals(t);
      }
    }
    for (const t of geneTracks) {
      const ref = GeneRef.layout(
        t.rows.filter((g) => !g.chr || norm(g.chr) === norm(chrom)),
        X,
        L,
        R,
      );
      backdrop(ref.height);
      label(
        t.remote ? (manifest.genome || 'Reference') + ' Genes' : t.name,
        'Genes & exons',
        y + ref.height / 2,
      );
      if (ref.models.length) parts.push(GeneRef.svg(ref, y));
      else text(L + 12, y + 27, 'No genes in view', 13, muted);
      y += ref.height + 6;
    }
    y += 4;
    axis();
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
            (locusOnly
              ? 'Locus figure'
              : table.length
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
  'layout',
  'promoters',
  'heading',
  'subtitle',
  'guides',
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
if (new URLSearchParams(location.search).get('view') === 'locus') $('layout').value = 'locus';
help();
init();
