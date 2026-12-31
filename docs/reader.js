async function inflateZlib(uint8) {
  if (typeof DecompressionStream === 'undefined') {
    throw new Error('Browser lacks DecompressionStream API (use modern Chrome/Edge).');
  }
  const ds = new DecompressionStream('deflate');
  const writer = ds.writable.getWriter();
  writer.write(uint8);
  writer.close();
  const resp = new Response(ds.readable);
  return new Uint8Array(await resp.arrayBuffer());
}

async function gunzipFile(file) {
  const ds = new DecompressionStream('gzip');
  const stream = file.stream().pipeThrough(ds);
  return await new Response(stream).text();
}

class ClientBigWig {
  constructor(file) {
    this.file = file;
    this.le = true;
    this.chroms = {};
    this.uncompBuf = 0;
    this.fullIndexOffset = 0;
  }
  async readSlice(offset, len) {
    const buf = await this.file.slice(offset, offset + len).arrayBuffer();
    return new DataView(buf);
  }
  u64(dv, off) {
    const lo = dv.getUint32(off, this.le);
    const hi = dv.getUint32(off + 4, this.le);
    return this.le ? hi * 4294967296 + lo : lo * 4294967296 + hi;
  }
  async init() {
    const hdr = await this.readSlice(0, 64);
    const magicLE = hdr.getUint32(0, true);
    if (magicLE === 0x888ffc26) this.le = true;
    else if (magicLE === 0x26fc8f88) this.le = false;
    else throw new Error('Not a valid BigWig file');
    const chromTreeOffset = this.u64(hdr, 8);
    this.fullIndexOffset = this.u64(hdr, 24);
    this.uncompBuf = hdr.getUint32(52, this.le);
    await this.parseChromTree(chromTreeOffset);
  }
  async parseChromTree(off) {
    const h = await this.readSlice(off, 32);
    const keySize = h.getUint32(8, this.le);
    const valSize = h.getUint32(12, this.le);
    await this.walkBpt(off + 32, keySize, valSize);
  }
  async walkBpt(off, keySize, valSize) {
    const n = await this.readSlice(off, 4);
    const isLeaf = n.getUint8(0);
    const count = n.getUint16(2, this.le);
    if (isLeaf) {
      const recLen = keySize + valSize;
      const buf = await this.readSlice(off + 4, count * recLen);
      const dec = new TextDecoder();
      for (let i = 0; i < count; i++) {
        const base = i * recLen;
        const bytes = new Uint8Array(buf.buffer, buf.byteOffset + base, keySize);
        const nul = bytes.indexOf(0);
        const name = dec.decode(nul >= 0 ? bytes.subarray(0, nul) : bytes);
        const cid = buf.getUint32(base + keySize, this.le);
        const csize = buf.getUint32(base + keySize + 4, this.le);
        this.chroms[name] = { cid, csize };
      }
    } else {
      const recLen = keySize + 8;
      const buf = await this.readSlice(off + 4, count * recLen);
      const kids = [];
      for (let i = 0; i < count; i++) kids.push(this.u64(buf, i * recLen + keySize));
      for (const k of kids) await this.walkBpt(k, keySize, valSize);
    }
  }
  resolveChrom(c) {
    if (this.chroms[c]) return c;
    if (c.startsWith('chr') && this.chroms[c.slice(3)]) return c.slice(3);
    if (!c.startsWith('chr') && this.chroms['chr' + c]) return 'chr' + c;
    return null;
  }
  async intervals(chrom, start, end) {
    const rc = this.resolveChrom(chrom);
    if (!rc) return [];
    const { cid } = this.chroms[rc];
    const blocks = [];
    await this.walkRtree(this.fullIndexOffset + 48, cid, start, end, blocks);
    const ivs = [];
    for (const [doff, dsize] of blocks) {
      if (ivs.length > 20000) throw Error('Zoom in to display dense BigWig tracks');
      const rawBuf = new Uint8Array(await this.file.slice(doff, doff + dsize).arrayBuffer());
      const data = this.uncompBuf > 0 ? await inflateZlib(rawBuf) : rawBuf;
      const dv = new DataView(data.buffer, data.byteOffset, data.byteLength);
      if (dv.byteLength < 24) continue;
      const bcid = dv.getUint32(0, this.le);
      const bstart = dv.getUint32(4, this.le);
      const bstep = dv.getUint32(12, this.le);
      const bspan = dv.getUint32(16, this.le);
      const btype = dv.getUint8(20);
      const cnt = dv.getUint16(22, this.le);
      if (bcid !== cid) continue;
      let p = 24;
      if (btype === 1) {
        for (let i = 0; i < cnt; i++) {
          const s = dv.getUint32(p, this.le),
            e = dv.getUint32(p + 4, this.le),
            v = dv.getFloat32(p + 8, this.le);
          p += 12;
          if (e > start && s < end) ivs.push([s, e, v]);
        }
      } else if (btype === 2) {
        for (let i = 0; i < cnt; i++) {
          const s = dv.getUint32(p, this.le),
            v = dv.getFloat32(p + 4, this.le);
          p += 8;
          if (s + bspan > start && s < end) ivs.push([s, s + bspan, v]);
        }
      } else if (btype === 3) {
        let cur = bstart;
        for (let i = 0; i < cnt; i++) {
          const v = dv.getFloat32(p, this.le);
          p += 4;
          if (cur + bspan > start && cur < end) ivs.push([cur, cur + bspan, v]);
          cur += bstep;
        }
      }
    }
    return ivs;
  }
  async walkRtree(off, qcid, qs, qe, out) {
    const h = await this.readSlice(off, 4);
    const isLeaf = h.getUint8(0);
    const count = h.getUint16(2, this.le);
    if (isLeaf) {
      const buf = await this.readSlice(off + 4, count * 32);
      for (let i = 0; i < count; i++) {
        const b = i * 32;
        const sc = buf.getUint32(b, this.le),
          sb = buf.getUint32(b + 4, this.le);
        const ec = buf.getUint32(b + 8, this.le),
          eb = buf.getUint32(b + 12, this.le);
        if (!(ec < qcid || sc > qcid || (ec === qcid && eb <= qs) || (sc === qcid && sb >= qe))) {
          out.push([this.u64(buf, b + 16), this.u64(buf, b + 24)]);
        }
      }
    } else {
      const buf = await this.readSlice(off + 4, count * 24);
      const kids = [];
      for (let i = 0; i < count; i++) {
        const b = i * 24;
        const sc = buf.getUint32(b, this.le),
          sb = buf.getUint32(b + 4, this.le);
        const ec = buf.getUint32(b + 8, this.le),
          eb = buf.getUint32(b + 12, this.le);
        if (!(ec < qcid || sc > qcid || (ec === qcid && eb <= qs) || (sc === qcid && sb >= qe))) {
          kids.push(this.u64(buf, b + 16));
        }
      }
      for (const k of kids) await this.walkRtree(k, qcid, qs, qe, out);
    }
  }
}
