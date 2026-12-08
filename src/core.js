// ===== ScreenText core: GF(256) Reed-Solomon, frame format, grid layout, locate & sample =====
var STX = (function () {
  'use strict';

  // ---------- GF(256), prim 0x11d ----------
  var EXP = new Uint8Array(512), LOG = new Uint8Array(256);
  (function () {
    var x = 1;
    for (var i = 0; i < 255; i++) { EXP[i] = x; LOG[x] = i; x <<= 1; if (x & 0x100) x ^= 0x11d; }
    for (i = 255; i < 512; i++) EXP[i] = EXP[i - 255];
  })();
  function gmul(a, b) { return (a === 0 || b === 0) ? 0 : EXP[LOG[a] + LOG[b]]; }
  function gdiv(a, b) { if (b === 0) throw new Error('div0'); return a === 0 ? 0 : EXP[(LOG[a] + 255 - LOG[b]) % 255]; }
  function gpow(a, p) { return EXP[(((LOG[a] * p) % 255) + 255) % 255]; }
  function ginv(a) { return EXP[255 - LOG[a]]; }

  // polynomials: arrays, highest degree first
  function pScale(p, x) { var r = new Array(p.length); for (var i = 0; i < p.length; i++) r[i] = gmul(p[i], x); return r; }
  function pAdd(p, q) {
    var n = Math.max(p.length, q.length), r = new Array(n).fill(0), i;
    for (i = 0; i < p.length; i++) r[i + n - p.length] = p[i];
    for (i = 0; i < q.length; i++) r[i + n - q.length] ^= q[i];
    return r;
  }
  function pMul(p, q) {
    var r = new Array(p.length + q.length - 1).fill(0);
    for (var j = 0; j < q.length; j++) for (var i = 0; i < p.length; i++) r[i + j] ^= gmul(p[i], q[j]);
    return r;
  }
  function pEval(p, x) { var y = p[0]; for (var i = 1; i < p.length; i++) y = gmul(y, x) ^ p[i]; return y; }

  var genCache = {};
  function genPoly(n) {
    if (genCache[n]) return genCache[n];
    var g = [1];
    for (var i = 0; i < n; i++) g = pMul(g, [1, gpow(2, i)]);
    return (genCache[n] = g);
  }

  function rsEncode(msg, nsym) { // msg: Uint8Array(k) -> Uint8Array(k+nsym)
    var gen = genPoly(nsym), out = new Uint8Array(msg.length + nsym);
    out.set(msg);
    for (var i = 0; i < msg.length; i++) {
      var c = out[i];
      if (c !== 0) for (var j = 1; j < gen.length; j++) out[i + j] ^= gmul(gen[j], c);
    }
    out.set(msg);
    return out;
  }

  function syndromes(msg, nsym) {
    var s = new Array(nsym + 1).fill(0);
    for (var i = 0; i < nsym; i++) s[i + 1] = pEval(msg, gpow(2, i));
    return s;
  }

  function errLocator(synd, nsym) { // Berlekamp-Massey
    var loc = [1], old = [1], shift = synd.length - nsym;
    for (var i = 0; i < nsym; i++) {
      var K = i + shift, delta = synd[K];
      for (var j = 1; j < loc.length; j++) delta ^= gmul(loc[loc.length - 1 - j], synd[K - j]);
      old = old.concat([0]);
      if (delta !== 0) {
        if (old.length > loc.length) {
          var nl = pScale(old, delta);
          old = pScale(loc, ginv(delta));
          loc = nl;
        }
        loc = pAdd(loc, pScale(old, delta));
      }
    }
    while (loc.length && loc[0] === 0) loc.shift();
    if ((loc.length - 1) * 2 > nsym) throw new Error('too many errors');
    return loc;
  }

  function findErrors(locRev, n) { // Chien search
    var errs = locRev.length - 1, pos = [];
    for (var i = 0; i < n; i++) if (pEval(locRev, gpow(2, i)) === 0) pos.push(n - 1 - i);
    if (pos.length !== errs) throw new Error('locator mismatch');
    return pos;
  }

  function correctErrata(msg, synd, pos) { // Forney
    var coef = pos.map(function (p) { return msg.length - 1 - p; });
    var loc = [1];
    coef.forEach(function (i) { loc = pMul(loc, pAdd([1], [gpow(2, i), 0])); });
    var prod = pMul(synd.slice().reverse(), loc);
    var ev = prod.slice(prod.length - loc.length).reverse(); // remainder mod x^(errs+1), reversed
    var X = coef.map(function (c) { return gpow(2, -(255 - c)); });
    var E = new Array(msg.length).fill(0);
    for (var i = 0; i < X.length; i++) {
      var Xi = X[i], Xinv = ginv(Xi), lp = 1;
      for (var j = 0; j < X.length; j++) if (j !== i) lp = gmul(lp, 1 ^ gmul(Xinv, X[j]));
      var y = gmul(Xi, pEval(ev.slice().reverse(), Xinv));
      if (lp === 0) throw new Error('forney div0');
      E[pos[i]] = gdiv(y, lp);
    }
    return pAdd(msg, E);
  }

  // returns Uint8Array(k) of corrected data or throws; .nerr attached
  function rsDecode(cw, nsym) {
    var msg = Array.prototype.slice.call(cw);
    var synd = syndromes(msg, nsym), bad = false;
    for (var i = 0; i < synd.length; i++) if (synd[i]) { bad = true; break; }
    var nerr = 0;
    if (bad) {
      var loc = errLocator(synd, nsym);
      var pos = findErrors(loc.slice().reverse(), msg.length);
      nerr = pos.length;
      msg = correctErrata(msg, synd, pos);
      var s2 = syndromes(msg, nsym);
      for (i = 0; i < s2.length; i++) if (s2[i]) throw new Error('uncorrectable');
    }
    var out = new Uint8Array(msg.slice(0, msg.length - nsym));
    out.nerr = nerr;
    return out;
  }

  // ---------- CRC32 ----------
  var CRC_T = (function () {
    var t = new Uint32Array(256);
    for (var n = 0; n < 256; n++) { var c = n; for (var k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; }
    return t;
  })();
  function crc32(buf) {
    var c = 0xffffffff;
    for (var i = 0; i < buf.length; i++) c = CRC_T[(c ^ buf[i]) & 0xff] ^ (c >>> 8);
    return (c ^ 0xffffffff) >>> 0;
  }

  // ---------- layout ----------
  // Grid of cols x rows cells (both odd, >= MIN_DIM). Four 7x7 finders in the corners with a
  // 1-cell white separator. Timing lines (alternating, black first) run along the finder centre
  // rows/cols (row 3, row rows-4, col 3, col cols-4) between the finders.
  // In 8-color mode (bpp=3), two 16x2 calibration strips (8 colors x 2x2 cells each) sit inside
  // the top/bottom timing lines so the decoder can dynamically calibrate RGB channels.
  var QUIET = 4, MIN_DIM = 25, MIN_DIM_COLOR = 33, BLOCK = 255, HDR = 23;
  var ECC_LEVELS = [64, 48, 32, 16]; // try strongest first: a high-ECC codeword is also a valid low-ECC one
  var PALETTE = [
    [0, 0, 0], [0, 0, 255], [0, 255, 0], [0, 255, 255],
    [255, 0, 0], [255, 0, 255], [255, 255, 0], [255, 255, 255]
  ];

  function calColorAt(c, r, cols, rows) { // returns 0..7 if (c,r) is in a color calibration strip, else -1
    if (cols < MIN_DIM_COLOR || rows < MIN_DIM_COLOR) return -1;
    if ((r === 4 || r === 5) && c >= 8 && c < 24) return (c - 8) >> 1;
    if ((r === rows - 6 || r === rows - 5) && c >= cols - 24 && c < cols - 8) return (c - (cols - 24)) >> 1;
    return -1;
  }

  function cellKind(c, r, cols, rows, bpp) { // 0 data, 1 black, 2 white, 3 calibration (color mode only)
    var fc = c < 8 ? c : (c >= cols - 8 ? c - (cols - 7) : -9);
    var fr = r < 8 ? r : (r >= rows - 8 ? r - (rows - 7) : -9);
    if (fc !== -9 && fr !== -9) { // corner region (8x8 incl. separator)
      if (fc < 0 || fc > 6 || fr < 0 || fr > 6) return 2; // separator
      var d = Math.max(Math.abs(fc - 3), Math.abs(fr - 3));
      return (d === 2) ? 2 : 1;
    }
    if (r === 3 || r === rows - 4) return ((c - 8) % 2 === 0) ? 1 : 2;
    if (c === 3 || c === cols - 4) return ((r - 8) % 2 === 0) ? 1 : 2;
    if (bpp === 3 && calColorAt(c, r, cols, rows) >= 0) return 3;
    return 0;
  }

  function colorMask(idx, cols) {
    var r = (idx / cols) | 0, c = idx - r * cols;
    return ((r * 3 + c * 5) ^ (r >> 1)) & 7;
  }

  var layoutCache = {};
  function dataCells(cols, rows, bpp) { // indices (r*cols+c) of data cells in reading order
    bpp = bpp === 3 ? 3 : 1;
    var key = cols + 'x' + rows + 'x' + bpp;
    if (layoutCache[key]) return layoutCache[key];
    var out = [];
    for (var r = 0; r < rows; r++) for (var c = 0; c < cols; c++) if (cellKind(c, r, cols, rows, bpp) === 0) out.push(r * cols + c);
    return (layoutCache[key] = new Uint32Array(out));
  }
  function blocksFor(cols, rows, bpp) {
    bpp = bpp === 3 ? 3 : 1;
    return Math.floor((dataCells(cols, rows, bpp).length * bpp) / (BLOCK * 8));
  }
  function payloadCap(cols, rows, nsym, bpp) {
    return blocksFor(cols, rows, bpp) * (BLOCK - nsym) - HDR;
  }

  // ---------- frame encode ----------
  function u32(b, o, v) { b[o] = v >>> 24; b[o + 1] = (v >>> 16) & 255; b[o + 2] = (v >>> 8) & 255; b[o + 3] = v & 255; }
  function r32(b, o) { return ((b[o] << 24) | (b[o + 1] << 16) | (b[o + 2] << 8) | b[o + 3]) >>> 0; }

  // returns Uint8Array(cols*rows):
  //   bpp=1 (BW): 0=white, 1=black
  //   bpp=3 (8-color): 0..7 index into PALETTE (0=black, 7=white)
  function encodeFrame(meta, chunk, cols, rows, nsym, bpp) {
    bpp = bpp === 3 ? 3 : 1;
    var nb = blocksFor(cols, rows, bpp), k = BLOCK - nsym;
    var payload = new Uint8Array(nb * k);
    if (HDR + chunk.length > payload.length) throw new Error('chunk too big for grid');
    var flags = (meta.flags & 15);
    if (bpp === 3) flags |= 2; else flags &= ~2;
    payload[0] = 0x53; payload[1] = 0x54; payload[3] = meta.idx; payload[4] = meta.count;
    payload[2] = flags | ((nsym / 16) << 4); // low nibble: flags, high nibble: ECC level
    payload[5] = meta.session >>> 8; payload[6] = meta.session & 255;
    u32(payload, 7, meta.total); u32(payload, 11, meta.crc); u32(payload, 15, meta.offset); u32(payload, 19, chunk.length);
    payload.set(chunk, HDR);
    var stream = new Uint8Array(nb * BLOCK);
    for (var j = 0; j < nb; j++) {
      var cw = rsEncode(payload.subarray(j * k, j * k + k), nsym);
      for (var i = 0; i < BLOCK; i++) stream[i * nb + j] = cw[i];
    }
    var grid = new Uint8Array(cols * rows), cells = dataCells(cols, rows, bpp), seed = 0x9e3779b9;
    if (bpp === 1) {
      for (var r = 0; r < rows; r++) for (var c = 0; c < cols; c++) {
        var kd = cellKind(c, r, cols, rows, 1);
        if (kd) grid[r * cols + c] = kd === 1 ? 1 : 0;
      }
      var totBits = stream.length * 8;
      for (var t = 0; t < cells.length; t++) {
        var bit;
        if (t < totBits) bit = (stream[t >> 3] >> (7 - (t & 7))) & 1;
        else { seed ^= seed << 13; seed ^= seed >>> 17; seed ^= seed << 5; bit = seed & 1; }
        grid[cells[t]] = bit;
      }
    } else {
      for (var r2 = 0; r2 < rows; r2++) for (var c2 = 0; c2 < cols; c2++) {
        var kd2 = cellKind(c2, r2, cols, rows, 3);
        if (kd2 === 1) grid[r2 * cols + c2] = 0;
        else if (kd2 === 2) grid[r2 * cols + c2] = 7;
        else if (kd2 === 3) grid[r2 * cols + c2] = calColorAt(c2, r2, cols, rows);
      }
      var totBits3 = stream.length * 8, bi = 0;
      for (var t3 = 0; t3 < cells.length; t3++) {
        var v = 0;
        for (var b = 0; b < 3; b++) {
          var bt;
          if (bi < totBits3) bt = (stream[bi >> 3] >> (7 - (bi & 7))) & 1;
          else { seed ^= seed << 13; seed ^= seed >>> 17; seed ^= seed << 5; bt = seed & 1; }
          v = (v << 1) | bt;
          bi++;
        }
        var idx = cells[t3];
        grid[idx] = v ^ colorMask(idx, cols);
      }
    }
    return grid;
  }

  // ---------- frame decode from a grid ----------
  function decodeGrid(vals, cols, rows, bpp) {
    bpp = bpp === 3 ? 3 : 1;
    var nb = blocksFor(cols, rows, bpp);
    if (nb < 1) return null;
    var cells = dataCells(cols, rows, bpp), stream = new Uint8Array(nb * BLOCK);
    var totBits = stream.length * 8;
    if (bpp === 1) {
      for (var t = 0; t < totBits; t++) if (vals[cells[t]]) stream[t >> 3] |= 1 << (7 - (t & 7));
    } else {
      var bi = 0;
      for (var t3 = 0; t3 < cells.length && bi < totBits; t3++) {
        var idx = cells[t3];
        var v = (vals[idx] ^ colorMask(idx, cols)) & 7;
        if (v & 4) stream[bi >> 3] |= 1 << (7 - (bi & 7));
        if (++bi < totBits && (v & 2)) stream[bi >> 3] |= 1 << (7 - (bi & 7));
        if (++bi < totBits && (v & 1)) stream[bi >> 3] |= 1 << (7 - (bi & 7));
        bi++;
      }
    }
    function block(j) { var cw = new Uint8Array(BLOCK); for (var i = 0; i < BLOCK; i++) cw[i] = stream[i * nb + j]; return cw; }
    for (var e = 0; e < ECC_LEVELS.length; e++) {
      var nsym = ECC_LEVELS[e], k = BLOCK - nsym, first;
      try { first = rsDecode(block(0), nsym); } catch (err) { continue; }
      if (first[0] !== 0x53 || first[1] !== 0x54 || (first[2] >> 4) * 16 !== nsym) continue;
      var payload = new Uint8Array(nb * k), nerr = first.nerr, failed = 0;
      payload.set(first, 0);
      for (var j = 1; j < nb; j++) {
        try { var d = rsDecode(block(j), nsym); nerr += d.nerr; payload.set(d, j * k); } catch (err) { failed++; }
      }
      if (failed) return { error: failed + '/' + nb + ' 个纠错块无法恢复（纠错等级 ' + nsym + '）' };
      var len = r32(payload, 19);
      if (HDR + len > payload.length) return { error: '帧头长度异常' };
      return {
        flags: payload[2] & 15, idx: payload[3], count: payload[4], session: (payload[5] << 8) | payload[6],
        total: r32(payload, 7), crc: r32(payload, 11), offset: r32(payload, 15),
        chunk: payload.slice(HDR, HDR + len), nsym: nsym, corrected: nerr, blocks: nb, bpp: bpp
      };
    }
    return null;
  }

  // ---------- image locate & sample ----------
  function toLuma(img) {
    var d = img.data, n = img.width * img.height, L = new Uint8Array(n);
    for (var i = 0, p = 0; i < n; i++, p += 4) L[i] = (d[p] * 77 + d[p + 1] * 150 + d[p + 2] * 29) >> 8;
    return L;
  }

  function ratioOK(r, u) { // runs [b,w,B,w,b] against 1:1:3:1:1
    var tol = Math.max(u * 0.5, 0.75);
    return Math.abs(r[0] - u) < tol && Math.abs(r[1] - u) < tol && Math.abs(r[2] - 3 * u) < tol * 1.6 &&
      Math.abs(r[3] - u) < tol && Math.abs(r[4] - u) < tol;
  }

  // check the 1:1:3:1:1 profile through (x,y) along one axis (dx=1: horizontal, dy=1: vertical); returns {center, u} or null
  function crossCheck(bin, W, H, x, y, dx, dy) {
    function at(px, py) { return bin[py * W + px]; }
    if (!at(x, y)) return null;
    var lim = dx ? W : H, p0 = dx ? x : y;
    function walk(dir, color) {
      var n = 0, p = start;
      while (true) {
        var q = p + dir;
        if (q < 0 || q >= lim) break;
        if ((dx ? at(q, y) : at(x, q)) !== color) break;
        p = q; n++;
      }
      start = p; return n;
    }
    var start = p0;
    var coreA = walk(-1, 1); var edgeA = start;
    start = edgeA - 1; if (start < 0 || (dx ? at(start, y) : at(x, start))) return null;
    var wA = walk(-1, 0) + 1; start--; if (start < 0 || !(dx ? at(start, y) : at(x, start))) return null;
    var bA = walk(-1, 1) + 1;
    start = p0;
    var coreB = walk(1, 1); var edgeB = start;
    start = edgeB + 1; if (start >= lim || (dx ? at(start, y) : at(x, start))) return null;
    var wB = walk(1, 0) + 1; start++; if (start >= lim || !(dx ? at(start, y) : at(x, start))) return null;
    var bB = walk(1, 1) + 1;
    var runs = [bA, wA, coreA + coreB + 1, wB, bB], tot = runs.reduce(function (a, b) { return a + b; }, 0), u = tot / 7;
    if (!ratioOK(runs, u)) return null;
    return { center: (edgeA + edgeB + 1) / 2, u: u };
  }

  function findFinders(bin, W, H) {
    var clusters = [];
    for (var y = 0; y < H; y++) {
      var row = y * W, colors = [], lens = [], starts = [], cur = bin[row], st = 0;
      for (var x = 1; x <= W; x++) {
        var v = x < W ? bin[row + x] : -1;
        if (v !== cur) { colors.push(cur); lens.push(x - st); starts.push(st); cur = v; st = x; }
      }
      for (var i = 0; i + 4 < colors.length; i++) {
        if (colors[i] !== 1) continue;
        var r = [lens[i], lens[i + 1], lens[i + 2], lens[i + 3], lens[i + 4]];
        var u = (r[0] + r[1] + r[2] + r[3] + r[4]) / 7;
        if (u < 1 || !ratioOK(r, u)) continue;
        var cx = starts[i + 2] + lens[i + 2] / 2;
        var vc = crossCheck(bin, W, H, Math.floor(cx), y, 0, 1);
        if (!vc || Math.abs(vc.u - u) > u * 0.5) continue;
        var hc = crossCheck(bin, W, H, Math.floor(cx), Math.floor(vc.center), 1, 0);
        if (!hc) continue;
        var fx = hc.center, fy = vc.center, fu = (hc.u + vc.u) / 2, merged = false;
        for (var k = 0; k < clusters.length; k++) {
          var cl = clusters[k];
          if (Math.abs(cl.x - fx) < 2 * fu && Math.abs(cl.y - fy) < 2 * fu) {
            cl.sx += fx; cl.sy += fy; cl.su += fu; cl.n++;
            cl.x = cl.sx / cl.n; cl.y = cl.sy / cl.n; cl.u = cl.su / cl.n; merged = true; break;
          }
        }
        if (!merged) clusters.push({ x: fx, y: fy, u: fu, sx: fx, sy: fy, su: fu, n: 1 });
      }
    }
    return clusters.filter(function (c) { return c.n >= Math.max(2, Math.round(c.u)); })
      .sort(function (a, b) { return b.n - a.n; }).slice(0, 40);
  }

  function rectangles(cl) {
    var out = [];
    function sim(a, b) { var q = a.u / b.u; return q > 0.6 && q < 1.6; }
    for (var a = 0; a < cl.length; a++) for (var b = 0; b < cl.length; b++) {
      var TL = cl[a], TR = cl[b], u = TL.u;
      if (!(TR.x - TL.x >= 17 * u && Math.abs(TR.y - TL.y) <= 3 * u && sim(TL, TR))) continue;
      for (var c = 0; c < cl.length; c++) {
        var BL = cl[c];
        if (!(BL.y - TL.y >= 17 * u && Math.abs(BL.x - TL.x) <= 3 * u && sim(TL, BL))) continue;
        for (var d = 0; d < cl.length; d++) {
          var BR = cl[d];
          if (Math.abs(BR.x - TR.x) <= 3 * u && Math.abs(BR.y - BL.y) <= 3 * u && sim(TL, BR))
            out.push({ TL: TL, TR: TR, BL: BL, BR: BR, area: (TR.x - TL.x) * (BL.y - TL.y), u: (TL.u + TR.u + BL.u + BR.u) / 4 });
        }
      }
    }
    return out.sort(function (p, q) { return q.area - p.area; }).slice(0, 6);
  }

  // count runs along the timing line between two finder centres => grid dimension
  function timingDim(bin, W, P, Q, u) {
    var n = Math.ceil(Math.max(Math.abs(Q.x - P.x), Math.abs(Q.y - P.y))), runs = [], prev = -1;
    for (var i = 0; i <= n; i++) {
      var x = Math.floor(P.x + (Q.x - P.x) * i / n), y = Math.floor(P.y + (Q.y - P.y) * i / n), v = bin[y * W + x];
      if (v === prev) runs[runs.length - 1]++; else { runs.push(1); prev = v; }
    }
    var minLen = u * 0.45, changed = true;
    while (changed) {
      changed = false;
      for (var j = 1; j < runs.length - 1; j++) if (runs[j] < minLen) { runs[j - 1] += runs[j] + runs[j + 1]; runs.splice(j, 2); changed = true; break; }
    }
    return runs.length + 8;
  }

  function lumaAt(L, W, H, x, y, h) {
    x = Math.floor(x); y = Math.floor(y);
    var s = 0, n = 0;
    for (var yy = y - h; yy <= y + h; yy++) for (var xx = x - h; xx <= x + h; xx++)
      if (xx >= 0 && yy >= 0 && xx < W && yy < H) { s += L[yy * W + xx]; n++; }
    return n ? s / n : 255;
  }

  // refine a dimension estimate: pick the n whose timing pattern (on both parallel lines) matches best
  function refineDim(L, W, H, est, lines, thr, h) {
    var best = est, bestScore = -1;
    for (var n = (est | 1) - 8; n <= est + 8; n += 2) {
      if (n < MIN_DIM) continue;
      var hit = 0, tot = 0;
      for (var li = 0; li < lines.length; li++) {
        var P = lines[li][0], Q = lines[li][1];
        for (var c = 8; c <= n - 9; c++) {
          var t = (c - 3) / (n - 7), black = lumaAt(L, W, H, P.x + (Q.x - P.x) * t, P.y + (Q.y - P.y) * t, h) < thr;
          if (black === ((c - 8) % 2 === 0)) hit++;
          tot++;
        }
      }
      var score = hit / tot - Math.abs(n - est) * 1e-4;
      if (score > bestScore) { bestScore = score; best = n; }
    }
    return best;
  }

  function rgbAt(D, W, H, x, y, h) {
    x = Math.floor(x); y = Math.floor(y);
    var sr = 0, sg = 0, sb = 0, n = 0;
    for (var yy = y - h; yy <= y + h; yy++) for (var xx = x - h; xx <= x + h; xx++) {
      if (xx >= 0 && yy >= 0 && xx < W && yy < H) {
        var p = (yy * W + xx) << 2;
        sr += D[p]; sg += D[p + 1]; sb += D[p + 2]; n++;
      }
    }
    return n ? [sr / n, sg / n, sb / n] : [255, 255, 255];
  }

  function gridXY(R, cols, rows, c, r) {
    var t = (c - 3) / (cols - 7), v = (r - 3) / (rows - 7);
    var tx = R.TL.x + (R.TR.x - R.TL.x) * t, ty = R.TL.y + (R.TR.y - R.TL.y) * t;
    var bx = R.BL.x + (R.BR.x - R.BL.x) * t, by = R.BL.y + (R.BR.y - R.BL.y) * t;
    return [tx + (bx - tx) * v, ty + (by - ty) * v];
  }

  function detectColorCal(D, W, H, R, cols, rows) {
    if (cols < MIN_DIM_COLOR || rows < MIN_DIM_COLOR) return null;
    var h = R.u >= 2 ? 1 : 0;
    var cal = new Array(8), satOk = 0;
    var rLo = 0, rHi = 0, gLo = 0, gHi = 0, bLo = 0, bHi = 0;
    for (var k = 0; k < 8; k++) {
      var p1 = gridXY(R, cols, rows, 8 + k * 2 + 0.5, 4.5);
      var p2 = gridXY(R, cols, rows, cols - 24 + k * 2 + 0.5, rows - 5.5);
      var c1 = rgbAt(D, W, H, p1[0], p1[1], h);
      var c2 = rgbAt(D, W, H, p2[0], p2[1], h);
      var rgb = [(c1[0] + c2[0]) / 2, (c1[1] + c2[1]) / 2, (c1[2] + c2[2]) / 2];
      cal[k] = rgb;
      if (k & 4) rHi += rgb[0]; else rLo += rgb[0];
      if (k & 2) gHi += rgb[1]; else gLo += rgb[1];
      if (k & 1) bHi += rgb[2]; else bLo += rgb[2];
      if (k >= 1 && k <= 6) {
        var mx = Math.max(rgb[0], rgb[1], rgb[2]), mn = Math.min(rgb[0], rgb[1], rgb[2]);
        if (mx - mn > 45) satOk++;
      }
    }
    rLo /= 4; rHi /= 4; gLo /= 4; gHi /= 4; bLo /= 4; bHi /= 4;
    if (satOk < 5 || (rHi - rLo) < 50 || (gHi - gLo) < 50 || (bHi - bLo) < 50) return null;
    return { cal: cal, rThr: (rLo + rHi) / 2, gThr: (gLo + gHi) / 2, bThr: (bLo + bHi) / 2 };
  }

  function sampleColorGrid(D, W, H, R, cols, rows, calInfo, kernel, mode) {
    var vals = new Uint8Array(cols * rows), cells = dataCells(cols, rows, 3);
    var cal = calInfo.cal, rT = calInfo.rThr, gT = calInfo.gThr, bT = calInfo.bThr;
    var tlx = R.TL.x, tly = R.TL.y, dtx = R.TR.x - tlx, dty = R.TR.y - tly;
    var blx = R.BL.x, bly = R.BL.y, dbx = R.BR.x - blx, dby = R.BR.y - bly;
    var invC = 1 / (cols - 7), invR = 1 / (rows - 7);
    for (var i = 0; i < cells.length; i++) {
      var idx = cells[i], r = (idx / cols) | 0, c = idx - r * cols;
      var t = (c - 3) * invC, v = (r - 3) * invR;
      var tx = tlx + dtx * t, ty = tly + dty * t;
      var bx = blx + dbx * t, by = bly + dby * t;
      var fx = tx + (bx - tx) * v, fy = ty + (by - ty) * v;
      var rr, gg, bb;
      if (kernel === 0) { // 1x1 center pixel
        var px = Math.floor(fx), py = Math.floor(fy);
        if (px >= 0 && py >= 0 && px < W && py < H) {
          var p0 = (py * W + px) << 2;
          rr = D[p0]; gg = D[p0 + 1]; bb = D[p0 + 2];
        } else { rr = gg = bb = 255; }
      } else if (kernel === 2) { // symmetric 2x2 inner core (ideal for 4px+ under YUV 4:2:0)
        var x0 = Math.floor(fx - 0.5), y0 = Math.floor(fy - 0.5);
        var sr2 = 0, sg2 = 0, sb2 = 0, n2 = 0;
        for (var yy2 = y0; yy2 <= y0 + 1; yy2++) for (var xx2 = x0; xx2 <= x0 + 1; xx2++) {
          if (xx2 >= 0 && yy2 >= 0 && xx2 < W && yy2 < H) {
            var p2 = (yy2 * W + xx2) << 2;
            sr2 += D[p2]; sg2 += D[p2 + 1]; sb2 += D[p2 + 2]; n2++;
          }
        }
        if (n2) { rr = sr2 / n2; gg = sg2 / n2; bb = sb2 / n2; } else { rr = gg = bb = 255; }
      } else { // 3x3 average (best for noisy / large cells)
        var cx = Math.floor(fx), cy = Math.floor(fy);
        var sr = 0, sg = 0, sb = 0, n = 0;
        for (var yy = cy - 1; yy <= cy + 1; yy++) for (var xx = cx - 1; xx <= cx + 1; xx++) {
          if (xx >= 0 && yy >= 0 && xx < W && yy < H) {
            var p = (yy * W + xx) << 2;
            sr += D[p]; sg += D[p + 1]; sb += D[p + 2]; n++;
          }
        }
        if (n) { rr = sr / n; gg = sg / n; bb = sb / n; } else { rr = gg = bb = 255; }
      }
      if (mode === 'thresh') {
        vals[idx] = (rr >= rT ? 4 : 0) | (gg >= gT ? 2 : 0) | (bb >= bT ? 1 : 0);
      } else {
        var best = 0, bestD = 1e9;
        for (var k = 0; k < 8; k++) {
          var dr = rr - cal[k][0], dg = gg - cal[k][1], db = bb - cal[k][2];
          var d2 = dr * dr + dg * dg + db * db;
          if (d2 < bestD) { bestD = d2; best = k; }
        }
        vals[idx] = best;
      }
    }
    return vals;
  }

  function sampleGrid(L, W, H, R, cols, rows, thr) {
    var bits = new Uint8Array(cols * rows), h = R.u >= 2.5 ? 1 : 0;
    for (var r = 0; r < rows; r++) {
      var v = (r - 3) / (rows - 7);
      for (var c = 0; c < cols; c++) {
        var t = (c - 3) / (cols - 7);
        var tx = R.TL.x + (R.TR.x - R.TL.x) * t, ty = R.TL.y + (R.TR.y - R.TL.y) * t;
        var bx = R.BL.x + (R.BR.x - R.BL.x) * t, by = R.BL.y + (R.BR.y - R.BL.y) * t;
        bits[r * cols + c] = lumaAt(L, W, H, tx + (bx - tx) * v, ty + (by - ty) * v, h) < thr ? 1 : 0;
      }
    }
    return bits;
  }

  function majority3(bin, W, H) { // 3x3 majority vote, removes isolated noise pixels
    var out = new Uint8Array(W * H);
    for (var y = 1; y < H - 1; y++) for (var x = 1; x < W - 1; x++) {
      var p = y * W + x;
      var s = bin[p - W - 1] + bin[p - W] + bin[p - W + 1] + bin[p - 1] + bin[p] + bin[p + 1] + bin[p + W - 1] + bin[p + W] + bin[p + W + 1];
      out[p] = s >= 5 ? 1 : 0;
    }
    return out;
  }

  // Decode a single image. Returns {frame, rect, cols, rows, color} | {error, rect?}
  function decodeImage(img) {
    var W = img.width, H = img.height, D = img.data, L = toLuma(img), lastRect = null, lastErr = '未找到定位标记（四角的回字形方块）';
    var passes = [[128, 0], [128, 1], [96, 1], [160, 1]]; // [threshold, majority-filter]
    for (var ti = 0; ti < passes.length; ti++) {
      var thr = passes[ti][0], bin = new Uint8Array(W * H);
      for (var i = 0; i < bin.length; i++) bin[i] = L[i] < thr ? 1 : 0;
      if (passes[ti][1]) bin = majority3(bin, W, H);
      var cl = findFinders(bin, W, H), rects = rectangles(cl);
      if (cl.length && !rects.length && ti === 0) lastErr = '找到 ' + cl.length + ' 个定位标记，但凑不齐四角（截图是否完整包含整个点阵？）';
      for (var ri = 0; ri < rects.length; ri++) {
        var R = rects[ri];
        var h = R.u >= 2.5 ? 1 : 0;
        // candidates: timing-pattern-refined size first, raw run count as fallback
        var c0 = timingDim(bin, W, R.TL, R.TR, R.u), r0 = timingDim(bin, W, R.TL, R.BL, R.u);
        var cs = [refineDim(L, W, H, c0, [[R.TL, R.TR], [R.BL, R.BR]], thr, h), c0];
        var rs = [refineDim(L, W, H, r0, [[R.TL, R.BL], [R.TR, R.BR]], thr, h), r0];
        var tried = {};
        for (var a = 0; a < 2; a++) for (var b = 0; b < 2; b++) {
          var cols = cs[a], rows = rs[b];
          if (tried[cols + 'x' + rows] || cols < MIN_DIM || rows < MIN_DIM || !(cols & 1) || !(rows & 1)) continue;
          tried[cols + 'x' + rows] = 1;
          var calInfo = detectColorCal(D, W, H, R, cols, rows), frameErr = null;
          if (calInfo) {
            var ks = R.u >= 3.2 ? [2, 0, 1] : [0, 2];
            var kNames = { 0: '1x1', 1: '3x3', 2: '2x2' };
            var modes = ['nearest', 'thresh'];
            for (var ki = 0; ki < ks.length; ki++) for (var mi = 0; mi < modes.length; mi++) {
              var vals = sampleColorGrid(D, W, H, R, cols, rows, calInfo, ks[ki], modes[mi]);
              var cfr = decodeGrid(vals, cols, rows, 3);
              if (cfr && !cfr.error) return { frame: cfr, rect: R, cols: cols, rows: rows, color: true, method: modes[mi] + '+' + kNames[ks[ki]] };
              if (cfr && cfr.error && !frameErr) frameErr = cfr.error;
            }
          }
          var bits = sampleGrid(L, W, H, R, cols, rows, thr);
          var fr = decodeGrid(bits, cols, rows, 1);
          if (fr && !fr.error) return { frame: fr, rect: R, cols: cols, rows: rows, color: false, method: 'bw' };
          lastErr = frameErr || (fr && fr.error) || ('点阵 ' + cols + '×' + rows + ' 解码失败');
          if (!lastRect) lastRect = { rect: R, cols: cols, rows: rows };
        }
      }
    }
    return lastRect ? { error: lastErr, rect: lastRect.rect, cols: lastRect.cols, rows: lastRect.rows } : { error: lastErr };
  }

  return {
    QUIET: QUIET, MIN_DIM: MIN_DIM, MIN_DIM_COLOR: MIN_DIM_COLOR, HDR: HDR, BLOCK: BLOCK, PALETTE: PALETTE,
    rsEncode: rsEncode, rsDecode: rsDecode, crc32: crc32,
    cellKind: cellKind, blocksFor: blocksFor, payloadCap: payloadCap,
    encodeFrame: encodeFrame, decodeGrid: decodeGrid, decodeImage: decodeImage
  };
})();
if (typeof module !== 'undefined') module.exports = STX;
