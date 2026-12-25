/* ============================================================
 * HexaLoom（六织码）JS 编码内核 + 六边形渲染
 * 与 hexaloom.py 的编码管线逐位一致：
 *   文本 → UTF-8 → [2 字节长度 + 载荷 + 补零] → RS(44,32) → 位流
 *        → 4 个 axial 掩模打分（六邻域惩罚）→ 格式区 CRC-6 → 渲染
 * 浏览器（window.Hexaloom）与 Node（module.exports）双端可用。
 * ============================================================ */
(function (global) {
  'use strict';

  // ---------- 常量（与 hexaloom.py 对齐） ----------
  var RING = 12;                       // 大六边形半径（格数）
  var NSYM = 12;                       // RS 校验字节，可纠 6 字节
  var CANVAS = 880;                    // 逻辑画布边长
  var CX = CANVAS / 2, CY = CANVAS / 2;
  var SIZE = 16.0;                     // 小六边形中心到顶点
  var SQ3 = Math.sqrt(3);
  var LINE = 2;                        // 格线宽
  var GAP = 2.6;                       // 实心格内缩白缝
  var FMT_CRC_POLY = 0x61;             // 0b1100001

  var THEMES = {
    mono: { hue0: 0, hue1: 0, val0: 0, val1: 0, frame: [0, 0, 0], colorize: false },
    jade: { hue0: 145, hue1: 180, val0: 0.30, val1: 0.44, frame: [125, 45, 70], colorize: true },
    ink:  { hue0: 205, hue1: 245, val0: 0.28, val1: 0.42, frame: [140, 95, 25], colorize: true },
    neon: { hue0: 265, hue1: 310, val0: 0.30, val1: 0.44, frame: [105, 35, 120], colorize: true }
  };

  // ---------- GF(2^8) ----------
  var PRIM = 0x11d;
  var EXP = new Array(512), LOG = new Array(256);
  (function () {
    var x = 1;
    for (var i = 0; i < 255; i++) {
      EXP[i] = x; LOG[x] = i;
      x <<= 1;
      if (x & 0x100) x ^= PRIM;
    }
    for (var j = 255; j < 512; j++) EXP[j] = EXP[j - 255];
  })();

  function gfMul(a, b) { return (a === 0 || b === 0) ? 0 : EXP[LOG[a] + LOG[b]]; }
  function gfDiv(a, b) {
    if (b === 0) throw new Error('GF: div by zero');
    return a === 0 ? 0 : EXP[((LOG[a] - LOG[b]) % 255 + 255) % 255];
  }
  function gfPow(a, n) {
    if (n === 0) return 1;
    return EXP[(LOG[a] * ((n % 255) + 255) % 255) % 255];
  }
  function polyEval(p, x) {
    var y = p[0];
    for (var i = 1; i < p.length; i++) y = gfMul(y, x) ^ p[i];
    return y;
  }
  function polyMul(p, q) {
    var r = new Array(p.length + q.length - 1).fill(0);
    for (var i = 0; i < p.length; i++)
      for (var j = 0; j < q.length; j++)
        r[i + j] ^= gfMul(p[i], q[j]);
    return r;
  }
  function rsGenerator(nsym) {
    var g = [1];
    for (var i = 0; i < nsym; i++) g = polyMul(g, [1, gfPow(2, i)]);
    return g;
  }
  function rsEncode(data, nsym) {
    var g = rsGenerator(nsym);
    var rem = new Array(g.length - 1).fill(0);
    for (var d = 0; d < data.length; d++) {
      var f = data[d] ^ rem[0];
      rem.shift(); rem.push(0);
      for (var i = 0; i < g.length - 1; i++) rem[i] ^= gfMul(g[i + 1], f);
    }
    return data.concat(rem);
  }

  // ---------- 蜂窝几何 ----------
  function hexDist(q, r) {
    return Math.max(Math.abs(q), Math.abs(r), Math.abs(q + r));
  }
  var DIRS = [[1, 0], [1, -1], [0, -1], [-1, 0], [-1, 1], [0, 1]];

  // 格点按 (q, r) 字典序固定，顺序本身是私有特征
  var CELLS = [], DIST = [], POS = {};
  for (var r = -RING; r <= RING; r++) {
    for (var q = -RING; q <= RING; q++) {
      if (hexDist(q, r) <= RING) {
        POS[q + ',' + r] = CELLS.length;
        CELLS.push([q, r]);
        DIST.push(hexDist(q, r));
      }
    }
  }

  var T = RING - 1;
  var ANCHOR_AX = [[T, 0], [-T, T], [0, -T]];
  var ANCHOR_SET = {};
  ANCHOR_AX.forEach(function (a) {
    ANCHOR_SET[POS[a[0] + ',' + a[1]]] = true;
    DIRS.forEach(function (d) {
      ANCHOR_SET[POS[(a[0] + d[0]) + ',' + (a[1] + d[1])]] = true;
    });
  });

  var EDGE = {}, INNER = [];
  CELLS.forEach(function (c, i) {
    if (DIST[i] === RING) EDGE[i] = true;
    else if (DIST[i] === RING - 1 && !ANCHOR_SET[i]) INNER.push(i);
  });
  var FMT_IDX = INNER.slice(0, 32);
  var FMT_A = FMT_IDX.filter(function (_, t) { return t % 2 === 0; });
  var FMT_B = FMT_IDX.filter(function (_, t) { return t % 2 === 1; });

  var FUNC = {};
  Object.keys(EDGE).forEach(function (k) { FUNC[k] = true; });
  Object.keys(ANCHOR_SET).forEach(function (k) { FUNC[k] = true; });
  FMT_IDX.forEach(function (i) { FUNC[i] = true; });

  var DATA_IDX = [];
  for (var i = 0; i < CELLS.length; i++) if (!FUNC[i]) DATA_IDX.push(i);
  DATA_IDX = DATA_IDX.slice(0, (DATA_IDX.length >> 3) << 3);
  var NBYTES = DATA_IDX.length >> 3;
  var K = NBYTES - NSYM;                     // 有效载荷 = 32 字节

  var DPOS = {};
  DATA_IDX.forEach(function (idx, t) { DPOS[idx] = t; });

  // ---------- 格式区 / 掩模 ----------
  function fmtBits(ecl, mid) {
    var v = (ecl << 3) | mid;
    var work = v << 6;
    for (var bit = 15; bit > 5; bit--) {
      if (work & (1 << bit)) work ^= FMT_CRC_POLY << (bit - 6);
    }
    var d = (v << 6) | (work & 0x3f);
    var out = [];
    for (var b = 15; b >= 0; b--) out.push((d >> b) & 1);
    return out;
  }

  function mod(n, m) { return ((n % m) + m) % m; }

  function maskBit(mid, q, r) {
    if (mid === 0) return mod(q + 2 * r, 2);
    if (mid === 1) return mod(q * r, 3) === 0 ? 1 : 0;
    if (mid === 2) return mod(q * q + r * r, 5) < 2 ? 1 : 0;
    return mod(Math.floor((q - r) / 3) + r, 2);
  }

  function penalty(bits, mid) {
    var p = 0, dark = 0;
    for (var t = 0; t < DATA_IDX.length; t++) {
      var i = DATA_IDX[t], q = CELLS[i][0], r = CELLS[i][1];
      var v = bits[t] ^ maskBit(mid, q, r);
      dark += v;
      for (var d = 0; d < 6; d++) {
        var nq = q + DIRS[d][0], nr = r + DIRS[d][1];
        var ni = POS[nq + ',' + nr];
        if (ni === undefined) continue;
        var nt = DPOS[ni];
        if (nt === undefined) continue;
        if ((bits[nt] ^ maskBit(mid, nq, nr)) === v) p += 1;
      }
    }
    p += Math.floor(Math.abs(dark / bits.length - 0.5) * 400);
    return p;
  }

  // ---------- 编码 ----------
  function utf8Bytes(text) {
    return Array.from(new TextEncoder().encode(text));
  }

  function encode(text) {
    var raw = utf8Bytes(text);
    if (raw.length + 2 > K) {
      throw new Error('容量 ' + K + ' 字节，当前需要 ' + (raw.length + 2));
    }
    var payload = [raw.length >> 8, raw.length & 0xff].concat(raw);
    while (payload.length < K) payload.push(0);
    var code = rsEncode(payload, NSYM);
    var bits = [];
    code.forEach(function (b) {
      for (var t = 0; t < 8; t++) bits.push((b >> (7 - t)) & 1);
    });
    var best = null;
    for (var mid = 0; mid < 4; mid++) {
      var p = penalty(bits, mid);
      if (best === null || p < best.penalty) best = { penalty: p, mask: mid };
    }
    return { bits: bits, mask: best.mask, penalty: best.penalty, bytes: raw.length };
  }

  // ---------- 渲染 ----------
  function axial(q, r) {
    return [CX + SIZE * SQ3 * (q + r / 2), CY + SIZE * 1.5 * r];
  }

  function hexPath(ctx, cx, cy, scale) {
    ctx.beginPath();
    for (var i = 0; i < 6; i++) {
      var a = (Math.PI / 180) * (60 * i + 30);
      var x = cx + scale * Math.cos(a), y = cy + scale * Math.sin(a);
      if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
    }
    ctx.closePath();
  }

  function rgb(c) { return 'rgb(' + c[0] + ',' + c[1] + ',' + c[2] + ')'; }

  function hsv2rgb(h, s, v) {
    h = mod(h, 360);
    var c = v * s, x = c * (1 - Math.abs(mod(h / 60, 2) - 1)), m = v - c;
    var seg = Math.floor(h / 60), rr, gg, bb;
    if (seg === 0) { rr = c; gg = x; bb = 0; }
    else if (seg === 1) { rr = x; gg = c; bb = 0; }
    else if (seg === 2) { rr = 0; gg = c; bb = x; }
    else if (seg === 3) { rr = 0; gg = x; bb = c; }
    else if (seg === 4) { rr = x; gg = 0; bb = c; }
    else { rr = c; gg = 0; bb = x; }
    return [Math.round((rr + m) * 255), Math.round((gg + m) * 255), Math.round((bb + m) * 255)];
  }

  function accent(q, r, theme) {
    var th = THEMES[theme] || THEMES.jade;
    if (!th.colorize) return [0, 0, 0];
    var hue = th.hue0 + (th.hue1 - th.hue0) * ((q + RING) / (2 * RING));
    var val = th.val0 + (th.val1 - th.val0) * ((r + RING) / (2 * RING));
    return hsv2rgb(hue, 185 / 255, val);
  }

  function drawHex(ctx, cx, cy, value, color, scale, frame) {
    if (scale === undefined) scale = SIZE;
    frame = frame || color;
    hexPath(ctx, cx, cy, scale); ctx.fillStyle = rgb(frame); ctx.fill();
    hexPath(ctx, cx, cy, scale - LINE); ctx.fillStyle = '#ffffff'; ctx.fill();
    if (value) {
      hexPath(ctx, cx, cy, scale - GAP); ctx.fillStyle = rgb(color); ctx.fill();
    }
  }

  /**
   * 把位流渲染进 canvas。
   * opts: { theme: 'mono'|'jade'|'ink'|'neon', pixelSize: 导出边长 }
   */
  function render(canvas, bits, mid, opts) {
    opts = opts || {};
    var theme = opts.theme || 'mono';
    var th = THEMES[theme] || THEMES.mono;
    var px = opts.pixelSize || CANVAS;
    canvas.width = px; canvas.height = px;
    var ctx = canvas.getContext('2d');
    var k = px / CANVAS;
    ctx.setTransform(k, 0, 0, k, 0, 0);
    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, CANVAS, CANVAS);

    var edgeCol = th.colorize ? th.frame : [0, 0, 0];
    var anchorCol = edgeCol;

    var fb = fmtBits(3, mid);
    var bmap = {};
    DATA_IDX.forEach(function (i, t) {
      bmap[i] = bits[t] ^ maskBit(mid, CELLS[i][0], CELLS[i][1]);
    });
    FMT_A.concat(FMT_B).forEach(function (i, t) {
      bmap[i] = fb[t % 16];
    });

    // (a) 外圈：一圈实心小六边形拼出大六边形轮廓
    Object.keys(EDGE).forEach(function (k2) {
      var i = +k2, p = axial(CELLS[i][0], CELLS[i][1]);
      drawHex(ctx, p[0], p[1], 1, edgeCol);
    });

    // (b) 数据 / 格式格：实心=1，描边空心=0
    CELLS.forEach(function (c, i) {
      if (bmap[i] === undefined) return;
      var p = axial(c[0], c[1]);
      drawHex(ctx, p[0], p[1], bmap[i], accent(c[0], c[1], theme));
    });

    // (c) 定位标：外圈 6 格实心 + 中心空心六边形
    ANCHOR_AX.forEach(function (a) {
      var p0 = axial(a[0], a[1]);
      DIRS.forEach(function (d) {
        var p = axial(a[0] + d[0], a[1] + d[1]);
        drawHex(ctx, p[0], p[1], 1, anchorCol);
      });
      hexPath(ctx, p0[0], p0[1], SIZE * 0.72); ctx.fillStyle = rgb(anchorCol); ctx.fill();
      hexPath(ctx, p0[0], p0[1], SIZE * 0.72 - LINE); ctx.fillStyle = '#ffffff'; ctx.fill();
    });
    return canvas;
  }

  function renderDataURL(bits, mid, opts) {
    var c = (typeof document !== 'undefined')
      ? document.createElement('canvas')
      : null;
    if (!c) throw new Error('renderDataURL 需要浏览器环境');
    render(c, bits, mid, opts);
    return c.toDataURL('image/png');
  }

  var Hexaloom = {
    RING: RING, NSYM: NSYM, K: K, NBYTES: NBYTES, CANVAS: CANVAS,
    CELLS: CELLS, DATA_IDX: DATA_IDX, THEMES: THEMES,
    encode: encode, render: render, renderDataURL: renderDataURL,
    utf8Bytes: utf8Bytes
  };

  if (typeof module !== 'undefined' && module.exports) module.exports = Hexaloom;
  global.Hexaloom = Hexaloom;
})(typeof window !== 'undefined' ? window : globalThis);
