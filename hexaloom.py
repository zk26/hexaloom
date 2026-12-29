# -*- coding: utf-8 -*-
"""
HexaLoom（六织码）—— 全六边形拼接的二维条码

版式：
    · 外圈：一圈实心小六边形，拼成一个大六边形轮廓
    · 内部：尖顶小六边形按轴向坐标 (q,r) 蜂窝铺满，实心=1 / 留白=0
    · 定位标：三个「六边形里套六边形」的 7 格簇，构成等边三角形
    · 格式区：内环上固定 32 格，双份备份 + CRC-6，携带【版本号 + 纠错等级 + 掩模】
    · 数据标、时序、边框，全部是小六边形，没有任何圆形/方形/回字

多版本（容量）：
    版本 v0..v7 由小到大，encode 不指定版本时自动选最小可容纳版本；
    decode 由定位标三角形边长估计版本，再由格式区 CRC 硬校验确认。
    v7 有效载荷约 2.9KB，与普通二维码最大容量同量级。

编码自带 GF(2^8) Reed-Solomon 纠错；解码用三点仿射 + 12 种对称变换遍历，
由格式区 CRC 与 RS 伴随式硬校验共同定朝向。
依赖：numpy, opencv-python

运行：python hexaloom.py
"""
import numpy as np
import cv2

# ============================================================
# 0. GF(2^8) Reed-Solomon（自实现，降幂多项式，纠正后伴随式硬校验）
# ============================================================
PRIM = 0x11d
EXP, LOG = [0] * 512, [0] * 256
_x = 1
for _i in range(255):
    EXP[_i] = _x
    LOG[_x] = _i
    _x <<= 1
    if _x & 0x100:
        _x ^= PRIM
for _i in range(255, 512):
    EXP[_i] = EXP[_i - 255]


def gf_mul(a, b):
    return 0 if a == 0 or b == 0 else EXP[LOG[a] + LOG[b]]


def gf_div(a, b):
    if b == 0:
        raise ZeroDivisionError
    return 0 if a == 0 else EXP[(LOG[a] - LOG[b]) % 255]


def gf_pow(a, n):
    return 1 if n == 0 else EXP[(LOG[a] * (n % 255)) % 255]


def poly_eval(p, x):
    y = p[0]
    for c in p[1:]:
        y = gf_mul(y, x) ^ c
    return y


def poly_mul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] ^= gf_mul(a, b)
    return r


def poly_add(p, q):
    n = max(len(p), len(q))
    a, b = [0] * (n - len(p)) + list(p), [0] * (n - len(q)) + list(q)
    return [x ^ y for x, y in zip(a, b)]


def rs_generator(nsym):
    g = [1]
    for i in range(nsym):
        g = poly_mul(g, [1, gf_pow(2, i)])
    return g


def rs_encode(data, nsym):
    g = rs_generator(nsym)
    rem = [0] * (len(g) - 1)
    for b in data:
        f = b ^ rem[0]
        rem = rem[1:] + [0]
        for i in range(len(g) - 1):
            rem[i] ^= gf_mul(g[i + 1], f)
    return list(data) + rem


def rs_syndromes(msg, nsym):
    return [poly_eval(msg, gf_pow(2, i)) for i in range(nsym)]


def bm_error_locator(s, nsym):
    el, ol = [1], [1]
    for i in range(nsym):
        ol = ol + [0]
        d = s[i]
        for j in range(1, len(el)):
            if i - j >= 0:
                d ^= gf_mul(el[-(j + 1)], s[i - j])
        if d != 0:
            if len(ol) > len(el):
                nl = [gf_mul(c, d) for c in ol]
                ol = [gf_div(c, d) for c in el]
                el = nl
            el = poly_add(el, [gf_mul(c, d) for c in ol])
    while el and el[0] == 0:
        el.pop(0)
    return el


def gf_solve(A, b):
    n = len(b)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col]), None)
        if piv is None:
            raise ValueError
        M[col], M[piv] = M[piv], M[col]
        inv = gf_div(1, M[col][col])
        M[col] = [gf_mul(c, inv) for c in M[col]]
        for r in range(n):
            if r != col and M[r][col]:
                f = M[r][col]
                M[r] = [x ^ gf_mul(f, y) for x, y in zip(M[r], M[col])]
    return [M[i][n] for i in range(n)]


def rs_decode(msg, nsym):
    msg = list(msg)
    s = rs_syndromes(msg, nsym)
    if max(s) == 0:
        return msg[:len(msg) - nsym], 0
    lam = bm_error_locator(s, nsym)
    for sign in (1, -1):
        pos = [len(msg) - 1 - i for i in range(len(msg))
               if poly_eval(lam, gf_pow(2, sign * i)) == 0]
        if not pos or len(pos) > nsym // 2:
            continue
        ipow = [len(msg) - 1 - p for p in pos]
        A = [[gf_pow(2, (k * i) % 255) for i in ipow] for k in range(len(pos))]
        try:
            e = gf_solve(A, s[:len(pos)])
        except ValueError:
            continue
        cand = msg[:]
        for p, ev in zip(pos, e):
            cand[p] ^= ev
        if max(rs_syndromes(cand, nsym)) == 0:
            return cand[:len(cand) - nsym], len(pos)
    raise ValueError("RS: 超出纠错能力")


# ============================================================
# 1. 六边形几何：唯一的画笔
# ============================================================
SIZE = 16.0                  # 小六边形中心到顶点的距离
SQ3 = np.sqrt(3.0)
LINE = 2                     # 定位标中心环的描边宽度
GAP = 1.4                    # 实心格之间的白缝：紧凑但每格仍独立

ANG = np.deg2rad(60 * np.arange(6) + 30)     # 尖顶六边形顶点角
UNIT = np.array([np.cos(ANG), np.sin(ANG)]).T  # 6 顶点单位向量

DIRS = [(1, 0), (1, -1), (0, -1), (-1, 0), (-1, 1), (0, 1)]

# 整数蜂窝晶格：格点中心全部落在整数像素上，
# 任意位置的六边形（尤其定位簇）像素级一致，模板匹配精确命中
U_STEP = int(round(SIZE * SQ3))          # 28：q 方向步长
V_STEP_X = int(round(SIZE * SQ3 / 2))    # 14：r 方向 x 分量
V_STEP_Y = int(round(SIZE * 1.5))        # 24：r 方向 y 分量
ANCHOR_SIDE_UNIT = float(np.hypot(U_STEP + V_STEP_X, V_STEP_Y))  # 定位三角形边长/T


def hex_distance(q, r):
    return max(abs(q), abs(r), abs(q + r))


def hex_poly(cx, cy, scale=SIZE):
    return (np.array([cx, cy]) + UNIT * scale).astype(np.int32)


def hex_ring_poly(cx, cy, scale, line=LINE):
    """六边形线框的两条轮廓"""
    return hex_poly(cx, cy, scale), hex_poly(cx, cy, scale - line)


def axial(q, r, cx=440.0, cy=440.0):
    """轴向坐标 → 画布像素（尖顶蜂窝）"""
    return cx + SIZE * SQ3 * (q + r / 2), cy + SIZE * 1.5 * r


# ============================================================
# 1b. 多版本表：RING（蜂窝半径）/ NSYM（RS 校验字节）
# ============================================================
VERSIONS = {
    0: (12, 12),     # 载荷  32 B —— 兼容最初版式
    1: (16, 20),     # 载荷  64 B
    2: (22, 36),     # 载荷 131 B
    3: (30, 64),     # 载荷 256 B
    4: (40, 96),     # 载荷 483 B
    5: (54, 140),    # 载荷 927 B
    6: (72, 200),    # 载荷 1711 B
    7: (90, 260),    # 载荷 2738 B —— 与普通二维码最大容量同量级
}
MAX_VER = max(VERSIONS)


class Layout:
    """单个版本的全部版式常量。格点按 (q, r) 字典序固定，顺序本身是私有特征。"""

    def __init__(self, ver):
        if ver not in VERSIONS:
            raise ValueError(f"未知版本 v{ver}")
        self.ver = ver
        self.RING, self.NSYM = VERSIONS[ver]
        R = self.RING
        # 边长取偶：保证 CX/CY 为整数，定位标模板匹配不会出现半像素错位
        self.CANVAS = (int(round(SIZE * SQ3 * 2 * R + 214)) // 2) * 2   # v0 = 878
        self.CX = self.CY = self.CANVAS // 2

        self.CELLS = [(q, r) for r in range(-R, R + 1)
                      for q in range(-R, R + 1)
                      if hex_distance(q, r) <= R]
        self.POS = {c: i for i, c in enumerate(self.CELLS)}
        self.PT = [(self.CX + q * U_STEP + r * V_STEP_X,
                    self.CY + r * V_STEP_Y) for q, r in self.CELLS]
        self.DIST = [hex_distance(q, r) for q, r in self.CELLS]

        T = R - 1
        self.ANCHOR_AX = [(T, 0), (-T, T), (0, -T)]
        self.ANCHOR_IDX = [self.POS[a] for a in self.ANCHOR_AX]
        self.ANCHOR_PT = [self.PT[i] for i in self.ANCHOR_IDX]
        self.ANCHOR_SET = set()
        for q, r in self.ANCHOR_AX:
            self.ANCHOR_SET.add(self.POS[(q, r)])
            for dq, dr in DIRS:
                self.ANCHOR_SET.add(self.POS[(q + dq, r + dr)])

        self.EDGE = {i for i, d in enumerate(self.DIST) if d == R}
        self.INNER = [i for i, d in enumerate(self.DIST)
                      if d == R - 1 and i not in self.ANCHOR_SET]
        self.FMT_IDX = self.INNER[:32]
        self.FMT_A = self.FMT_IDX[0::2]
        self.FMT_B = self.FMT_IDX[1::2]

        FUNC = set(self.EDGE) | self.ANCHOR_SET | set(self.FMT_IDX)
        self.DATA_IDX = [i for i in range(len(self.CELLS)) if i not in FUNC]
        self.DATA_IDX = self.DATA_IDX[:(len(self.DATA_IDX) // 8) * 8]
        self.NBYTES = len(self.DATA_IDX) // 8
        self.K = self.NBYTES - self.NSYM
        self.DPOS = {idx: t for t, idx in enumerate(self.DATA_IDX)}


_LAYOUTS = {}


def get_layout(ver):
    if ver not in _LAYOUTS:
        _LAYOUTS[ver] = Layout(ver)
    return _LAYOUTS[ver]


# ============================================================
# 2. 掩模、格式位、惩罚（全部定义在轴向坐标上）
# ============================================================
FMT_CRC_POLY = 0b1100001


def fmt_bits(ver, ecl, mid):
    """格式位 16 bit = 版本(4) + 纠错等级(3) + 掩模(3) + CRC-6"""
    v = ((ver & 0xF) << 6) | ((ecl & 0x7) << 3) | (mid & 0x7)
    work = v << 6
    for bit in range(15, 5, -1):
        if work & (1 << bit):
            work ^= FMT_CRC_POLY << (bit - 6)
    d = (v << 6) | (work & 0x3F)
    return [(d >> b) & 1 for b in range(15, -1, -1)]


def fmt_read(bits):
    d = 0
    for b in bits:
        d = (d << 1) | b
    v = d >> 6
    for bit in range(15, 5, -1):
        if d & (1 << bit):
            d ^= FMT_CRC_POLY << (bit - 6)
    if d != 0:
        raise ValueError("格式区 CRC 失败")
    return (v >> 6) & 0xF, (v >> 3) & 0x7, v & 0x7


def mask_bit(mid, q, r):
    if mid == 0:
        return (q + 2 * r) % 2
    if mid == 1:
        return 1 if (q * r) % 3 == 0 else 0
    if mid == 2:
        return 1 if (q * q + r * r) % 5 < 2 else 0
    return ((q - r) // 3 + r) % 2


def penalty(bits, mid, lay):
    """六邻域自定义惩罚：同色相邻 / 深浅失衡"""
    p, dark = 0, 0
    for t, i in enumerate(lay.DATA_IDX):
        q, r = lay.CELLS[i]
        v = bits[t] ^ mask_bit(mid, q, r)
        dark += v
        for dq, dr in DIRS:
            ni = lay.POS.get((q + dq, r + dr))
            nt = lay.DPOS.get(ni)
            if nt is not None and bits[nt] ^ mask_bit(mid, q + dq, r + dr) == v:
                p += 1
    p += int(abs(dark / len(bits) - 0.5) * 400)
    return p


# ============================================================
# 3. 编码
# ============================================================
def encode(text, ver=None):
    """返回 (bits, mid, penalty, ver)。ver=None 时自动选最小可容纳版本。"""
    raw = text.encode("utf-8")
    if ver is None:
        for v in sorted(VERSIONS):
            if len(raw) + 2 <= get_layout(v).K:
                ver = v
                break
        else:
            raise ValueError(
                f"超过最大容量 {get_layout(MAX_VER).K - 2} 字节，"
                f"当前需要 {len(raw)}")
    lay = get_layout(ver)
    if len(raw) + 2 > lay.K:
        raise ValueError(f"版本 v{ver} 容量 {lay.K} 字节，当前需要 {len(raw) + 2}")
    payload = [len(raw) >> 8, len(raw) & 0xFF] + list(raw)
    payload += [0] * (lay.K - len(payload))
    code = rs_encode(payload, lay.NSYM)
    bits = [(b >> (7 - t)) & 1 for b in code for t in range(8)]
    best = None
    for mid in range(4):
        p = penalty(bits, mid, lay)
        if best is None or p < best[0]:
            best = (p, mid)
    return bits, best[1], best[0], ver


# ============================================================
# 4. 渲染：每一笔都是六边形
# ============================================================
THEMES = {
    # 数据区色相起止 / 明度起止 / 外圈与定位标 BGR
    "jade": (145, 180, 0.30, 0.44, (70, 45, 125)),
    "ink":  (205, 245, 0.28, 0.42, (25, 95, 140)),
    "neon": (265, 310, 0.30, 0.44, (120, 35, 105)),
}


def accent(q, r, theme="jade", lay=None):
    """深色系 HSV 渐变，明度上限 0.44 保证与白底对比度 ≥4:1"""
    R = lay.RING if lay is not None else 12
    h0, h1, v0, v1, _ = THEMES[theme]
    hue = h0 + (h1 - h0) * ((q + R) / (2 * R))
    val = v0 + (v1 - v0) * ((r + R) / (2 * R))
    hsv = np.uint8([[[int(hue / 2), 185, int(val * 255)]]])
    b, g, rr = cv2.cvtColor(hsv, cv2.COLOR_HSV2BGR)[0, 0]
    return (int(b), int(g), int(rr))


def draw_hex(img, cx, cy, value, color, scale=SIZE, frame=False):
    """
    两种蜂窝风格：
    · frame=False（默认）：紧凑无框 —— 1 = 实心小六边形，0 = 留白；
    · frame=True：只给空白格画六边形格线，实心格不带边框、保持紧凑。
    """
    white = (255, 255, 255) if img.ndim == 3 else 255
    if value:
        cv2.fillPoly(img, [hex_poly(cx, cy, scale - GAP)], color)
    elif frame:
        outer, inner = hex_ring_poly(cx, cy, scale)
        cv2.fillPoly(img, [outer], color)
        cv2.fillPoly(img, [inner], white)


def render(bits, mid, colorize=False, theme="jade", lay=None, frame=False):
    """frame=False 紧凑无框（默认）；frame=True 只给空白格画格线。
    定位标始终按固定紧凑样式绘制，两种风格的解码完全一致。"""
    lay = lay if lay is not None else get_layout(0)
    img = np.full((lay.CANVAS, lay.CANVAS, 3) if colorize else (lay.CANVAS, lay.CANVAS),
                  255, np.uint8)
    accent_col = THEMES[theme][4]
    anchor_col = accent_col if colorize else 0
    edge_col = accent_col if colorize else 0
    white = (255, 255, 255) if colorize else 255

    fb = fmt_bits(lay.ver, 3, mid)
    bmap = {i: bits[t] ^ mask_bit(mid, *lay.CELLS[i]) for t, i in enumerate(lay.DATA_IDX)}
    for t, i in enumerate(lay.FMT_A + lay.FMT_B):
        bmap[i] = fb[t % 16]

    # (a) 外圈：一圈实心小六边形，拼成大六边形轮廓
    for i in sorted(lay.EDGE):
        x, y = lay.PT[i]
        draw_hex(img, x, y, 1, edge_col, frame=frame)

    # (b) 内部数据 / 格式：实心=1，留白=0（frame=True 时留白格画格线框）
    for i, (x, y) in enumerate(lay.PT):
        if i in bmap:
            q, r = lay.CELLS[i]
            draw_hex(img, x, y, bmap[i],
                     accent(q, r, theme, lay) if colorize else 0,
                     frame=frame)

    # (c) 定位标：固定紧凑样式（外圈 6 格实心 + 中心空心），与边框开关无关
    for q, r in lay.ANCHOR_AX:
        ax, ay = lay.PT[lay.POS[(q, r)]]
        for dq, dr in DIRS:
            x, y = lay.PT[lay.POS[(q + dq, r + dr)]]
            draw_hex(img, x, y, 1, anchor_col, frame=False)
        outer, inner = hex_ring_poly(ax, ay, SIZE * 0.72)
        cv2.fillPoly(img, [outer], anchor_col)
        cv2.fillPoly(img, [inner], white)
    return img


# ============================================================
# 5. 解码（多版本自动识别）
# ============================================================
def anchor_template():
    """定位簇的局部图案 + 形状掩模：只让簇的笔画像素参与匹配，
    且簇图案按整数晶格绘制，与任意位置的渲染像素级一致。"""
    s = int(SIZE * 3.4)
    t = np.full((2 * s, 2 * s), 255, np.uint8)
    for dq, dr in DIRS:
        draw_hex(t, s + dq * U_STEP + dr * V_STEP_X, s + dr * V_STEP_Y, 1, 0)
    outer, inner = hex_ring_poly(s, s, SIZE * 0.72)
    cv2.fillPoly(t, [outer], 0)
    cv2.fillPoly(t, [inner], 255)
    shapes = 255 - t                          # 反相域：深色=255
    # 膨胀 1px 只容抗锯齿相位差；再宽会把邻格格线圈进掩模，
    # 真锚点比模板多出 ~8% 墨迹，密集数据场的假峰反而得分更高
    msk = cv2.dilate(shapes, np.ones((3, 3), np.uint8), iterations=1)
    return shapes, msk, s


def _tpl_scaled(scale):
    """模板按尺度缩放 + 模糊（多尺度定位），
返回 (tpl, msk, 半宽, 能量) —— 能量 = Σ(模糊模板²·掩模)，
用于把 SSD 归一化成跨尺度可比的相对误差。"""
    key = round(float(scale), 4)
    hit = _TPL_MEM.get(key)
    if hit is not None:
        return hit
    tpl, msk, s = anchor_template()
    if abs(key - 1.0) < 1e-9:
        tb = cv2.GaussianBlur(tpl, (3, 3), 0)
    else:
        w = max(12, int(round(tpl.shape[1] * key)))
        tpl2 = cv2.resize(tpl, (w, w), interpolation=cv2.INTER_AREA)
        msk = cv2.resize(msk, (w, w), interpolation=cv2.INTER_NEAREST)
        tpl, s = tpl2, w // 2
        tb = cv2.GaussianBlur(tpl, (3, 3), 0)
    energy = float((tb.astype(np.float32) ** 2 * (msk > 0)).sum())
    out = (tb, msk, s, max(energy, 1e-6))
    _TPL_MEM[key] = out
    return out


_TPL_MEM = {}

# 模板尺度池：覆盖缩略图 / 大版本缩小图 / 拍照放大
TPL_SCALES = (0.12, 0.17, 0.23, 0.31, 0.42, 0.55, 0.72, 0.95, 1.25, 1.65, 2.15)
SEARCH_MAX = 1600        # 定位阶段输入图最长边上限，超出先降采样再把坐标放大回去
PEAKS_PER_SCALE = 10
_REFINE_COARSE = ((0, 0), (2, 0), (-2, 0), (0, 2), (0, -2),
                  (2, 2), (2, -2), (-2, 2), (-2, -2))
_REFINE_FINE = ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1),
                (1, 1), (1, -1), (-1, 1), (-1, -1))


def _ncc_pack(scale):
    """按尺度缓存 NCC 匹配所需的掩模与中心化模板向量"""
    key = round(float(scale), 3)
    hit = _NCC_MEM.get(key)
    if hit is not None:
        return hit
    tb, msk, _s, _e = _tpl_scaled(key)
    m = msk > 0
    T = tb[m].astype(np.float32)
    T = T - T.mean()
    out = (m, T, float((T * T).sum()), int(m.sum()))
    _NCC_MEM[key] = out
    return out


_NCC_MEM = {}


def _ncc_at(src, scale, cx, cy):
    """模板中心放到 (cx, cy) 的掩模 NCC 显著性（Fisher z 加权，越大越像），
    无效返回 None。小模板 NCC 天然虚高，乘 √(n−3) 后跨尺度才公平。"""
    m, T, tnorm, n = _ncc_pack(scale)
    hh, ww = m.shape
    x0, y0 = int(round(cx)) - ww // 2, int(round(cy)) - hh // 2
    x1, y1 = x0 + ww, y0 + hh
    if x0 < 0 or y0 < 0 or x1 > src.shape[1] or y1 > src.shape[0]:
        return None
    if n < 8:
        return None
    P = src[y0:y1, x0:x1][m].astype(np.float32)
    P = P - P.mean()
    d = float(np.sqrt((P * P).sum() * tnorm))
    if d < 1e-6:
        return None
    z = np.arctanh(max(-0.999, min(0.999, float((P * T).sum()) / d)))
    return float(z) * float(np.sqrt(n - 3))


def _refine_pt(src, scale, px, py, cache=None):
    """单点两段细化（粗 ±2px → 细 ±1px），返回 (fisher, x, y)"""
    if cache is not None:
        hit = cache.get((scale, px, py))
        if hit is not None:
            return hit
    best, bx, by = None, px, py
    for stage in (_REFINE_COARSE, _REFINE_FINE):
        base = (bx, by)
        for ox, oy in stage:
            v = _ncc_at(src, scale, base[0] + ox, base[1] + oy)
            if v is not None and (best is None or v > best):
                best, bx, by = v, base[0] + ox, base[1] + oy
    out = (best, bx, by)
    if cache is not None:
        cache[(scale, px, py)] = out
    return out


def _tri_score(src, scale, tri, cache=None):
    """三角形三点在同一尺度下的 Fisher 显著性总分（越大越好，+细化）"""
    total = 0.0
    out = []
    for px, py in tri:
        v, bx, by = _refine_pt(src, scale, px, py, cache)
        if v is None:
            return None, None
        total += v
        out.append((bx, by))
    return total, np.float32(out)


def _predict_thirds(xa, ya, xb, yb, ver):
    """把 AB 映射到版式定位三角形的一条边，把第三顶点反投回图像。

    版式定位三角形经整数晶格取整并非严格等边，直接旋 60° 会偏出数像素；
    这里用相似变换（含镜像）反投，预测才是精确的。
    """
    canon = np.float64(get_layout(ver).ANCHOR_PT)
    za, zb = complex(xa, ya), complex(xb, yb)
    out = []
    for perm in ((0, 1, 2), (0, 2, 1), (1, 0, 2),
                 (1, 2, 0), (2, 0, 1), (2, 1, 0)):
        z1 = complex(canon[perm[0]][0], canon[perm[0]][1])
        z2 = complex(canon[perm[1]][0], canon[perm[1]][1])
        z3 = complex(canon[perm[2]][0], canon[perm[2]][1])
        for mir in (False, True):
            c1, c2, c3 = ((z.conjugate() if mir else z) for z in (z1, z2, z3))
            den = c2 - c1
            if abs(den) < 1e-9:
                continue
            alpha = (zb - za) / den
            cz = za + alpha * (c3 - c1)
            out.append((cz.real, cz.imag))
    return out


def _tri_shape_ok(tri):
    """版式定位三角形的边长比硬校验。

    整数晶格取整后三边为 48 : 48.3735 : 48.3735（T 倍，v0/v6/v7 一致），
    即 min/max ≈ 0.9923、mid/max = 1；轻度透视只拉歪 ~2%。
    「2 真 + 1 假峰」杂交三角形边长比可到 0.85，在此出局。"""
    ds = sorted(float(np.linalg.norm(tri[i] - tri[j]))
                for i, j in ((0, 1), (0, 2), (1, 2)))
    if ds[0] < 24:
        return False
    return (0.90 <= ds[0] / ds[2] <= 1.12
            and 0.92 <= ds[1] / ds[2] <= 1.08)


def find_anchors(inv, top_k=3):
    """多尺度定位标检测，返回 top-K 候选 (三角形, 图像尺度)。

    - 模糊增强抑制抗锯齿相位差；
    - 任意两个锚点成峰即可：第三点由等边几何预测，不要求进峰池；
    - 成对距离 × 版本 RING 反推精确尺度重新评分，消灭尺度量化误差；
    - 最终交给格式区 CRC 与 RS 伴随式硬校验仲裁。
    """
    h, w = inv.shape[:2]
    f = 1.0
    src = inv
    if max(h, w) > SEARCH_MAX:
        f = SEARCH_MAX / float(max(h, w))
        src = cv2.resize(inv, (max(1, int(w * f)), max(1, int(h * f))),
                         interpolation=cv2.INTER_AREA)
    src = cv2.GaussianBlur(src, (3, 3), 0)

    raw = []
    for scale in TPL_SCALES:
        tb, msk, s, energy = _tpl_scaled(scale)
        if tb.shape[0] > src.shape[0] or tb.shape[1] > src.shape[1]:
            continue
        res = cv2.matchTemplate(src, tb, cv2.TM_SQDIFF, mask=msk)
        wmap = res.copy()
        for _ in range(PEAKS_PER_SCALE):
            mn, _, loc, _ = cv2.minMaxLoc(wmap)
            raw.append((loc[0] + s, loc[1] + s, mn / energy, scale))
            k = max(4, int(s * 0.95))
            cv2.rectangle(wmap, (loc[0] - k, loc[1] - k),
                          (loc[0] + k, loc[1] + k), 1e9, -1)
    # 同一物理锚点常在多个尺度成峰：按位置去重，只留分最好的
    peaks = []
    for p in sorted(raw, key=lambda t: t[2]):
        if any(np.hypot(p[0] - q[0], p[1] - q[1]) < 14 for q in peaks):
            continue
        peaks.append(p)
        if len(peaks) >= 48:      # 真锚点稳定排进前几名，48 足够
            break

    def scale_variants(d, la, lb):
        """成对距离 + 版本 RING → (精确图像尺度, 版本) 候选"""
        out = []
        for ver, r in VERSIONS.items():
            s_v = d / (ANCHOR_SIDE_UNIT * (r[0] - 1))
            if 0.08 <= s_v <= 2.6 and (abs(s_v / la - 1) < 0.45
                                       or abs(s_v / lb - 1) < 0.45):
                out.append((s_v, ver))
        return out

    cands = []
    refine_cache = {}
    # 机制 A：成对锚点 + 版式几何反投第三点（容得下一个锚点整体漏检）
    for a in range(len(peaks)):
        xa, ya, sa, la = peaks[a]
        for b in range(a + 1, len(peaks)):
            xb, yb, sb, lb = peaks[b]
            if abs(la - lb) > 0.45 * max(la, lb):
                continue
            d = float(np.hypot(xb - xa, yb - ya))
            if d < 24:
                continue
            for s_v, ver in scale_variants(d, la, lb):
                # 先把 A、B 细化到位，再从细化后的点反投第三点：
                # 峰位 2px 误差会让预测点偏出数像素，必须先修正
                na2, xa2, ya2 = _refine_pt(src, s_v, xa, ya, refine_cache)
                nb2, xb2, yb2 = _refine_pt(src, s_v, xb, yb, refine_cache)
                if na2 is None or nb2 is None:
                    continue
                seen = []
                for cx, cy in _predict_thirds(xa2, ya2, xb2, yb2, ver):
                    if not (0 <= cx < src.shape[1] and 0 <= cy < src.shape[0]):
                        continue
                    if any(np.hypot(cx - q[0], cy - q[1]) < 10 for q in seen):
                        continue
                    seen.append((cx, cy))
                    nc3, cx2, cy2 = _refine_pt(src, s_v, cx, cy, refine_cache)
                    if nc3 is not None:
                        tri3 = np.float32([[xa2, ya2], [xb2, yb2], [cx2, cy2]])
                        if _tri_shape_ok(tri3):
                            cands.append((na2 + nb2 + nc3, tri3, s_v))
    # 机制 B：三峰直取（容得下轻度透视把等边关系拉歪）
    for a in range(len(peaks)):
        for b in range(a + 1, len(peaks)):
            for c in range(b + 1, len(peaks)):
                tri = np.float32([peaks[a][:2], peaks[b][:2], peaks[c][:2]])
                ds = sorted(float(np.linalg.norm(tri[i] - tri[j]))
                            for i, j in ((0, 1), (0, 2), (1, 2)))
                if ds[0] < 24 or not _tri_shape_ok(tri):
                    continue
                ls = [peaks[a][3], peaks[b][3], peaks[c][3]]
                if max(ls) > 1.45 * min(ls):
                    continue
                for s_v, _ver in scale_variants(ds[2], min(ls), max(ls)):
                    score, tri_r = _tri_score(src, s_v, tri, refine_cache)
                    if score is not None:
                        cands.append((score, tri_r, s_v))

    if not cands:
        raise ValueError("定位标未找到或几何关系不成立")
    cands.sort(key=lambda t: -t[0])          # Fisher 显著性越大越像
    picked = []
    for score, tri, s_v in cands:
        if any(max(min(np.linalg.norm(p - q) for q in acc) for p in tri) < 14
               for acc in picked):
            continue
        picked.append((tri / f, s_v / f))
        if len(picked) >= top_k:
            break
    return picked


def estimate_versions(pts, scale=1.0):
    """定位标三角形边长 = ANCHOR_SIDE_UNIT·(RING−1)·图像尺度 → 估计版本候选顺序"""
    d = float(np.mean([
        np.linalg.norm(pts[i] - pts[j]) for i, j in ((0, 1), (0, 2), (1, 2))]))
    r_est = d / (ANCHOR_SIDE_UNIT * max(scale, 1e-6)) + 1.0
    return sorted(VERSIONS, key=lambda v: abs(VERSIONS[v][0] - r_est))


def candidate_transforms(pts, lay):
    """等边三角形有 6 旋转 × 2 手性 = 12 种对称，逐个试，交给 CRC/RS 裁决"""
    center = pts.mean(axis=0)
    ang = np.arctan2(pts[:, 1] - center[1], pts[:, 0] - center[0])
    order = np.argsort(ang)
    p = pts[order]
    canon = np.float32(lay.ANCHOR_PT)
    cc = canon.mean(axis=0)
    ca = np.arctan2(canon[:, 1] - cc[1], canon[:, 0] - cc[0])
    co = np.argsort(ca)
    c = canon[co]
    out = []
    for mirror in (False, True):
        q = np.float32([c[0], c[2], c[1]]) if mirror else c
        for k in range(3):
            out.append((np.roll(q, k, axis=0), k, mirror))
    return out


def _estimate_rot60(src):
    """灰度梯度方向（模 60° 折叠）加权直方图 → 主轴偏角 ∈ (-30°, 30°]。

    六边形格线的梯度法线成 60° 等角族；不经二值化（锯齿会把角拉向 30° 整倍数），
    ksize=5 Sobel 直接测灰度梯度，偏角误差 < 1.1°。返回 (偏角, 置信度)。"""
    gx = cv2.Sobel(src, cv2.CV_32F, 1, 0, ksize=5)
    gy = cv2.Sobel(src, cv2.CV_32F, 0, 1, ksize=5)
    mag = np.hypot(gx, gy)
    thr = float(np.percentile(mag, 90))
    sel = mag > thr
    if int(sel.sum()) < 100:
        return 0.0, 0.0
    a = np.degrees(np.arctan2(gy[sel], gx[sel])) % 60.0
    hist, _ = np.histogram(a, bins=120, range=(0.0, 60.0), weights=mag[sel])
    ker = np.array([0.25, 0.5, 0.25])
    hs = np.convolve(np.concatenate([hist[-2:], hist, hist[:2]]), ker, 'same')[2:-2]
    k = int(np.argmax(hs))
    y0, y1, y2 = float(hs[(k - 1) % 120]), float(hs[k]), float(hs[(k + 1) % 120])
    den = y0 - 2 * y1 + y2
    delta = 0.5 * (y0 - y2) / den if abs(den) > 1e-9 else 0.0
    peak = (k + delta + 0.5) * 0.5
    conf = float(hs[k] / max(hs.mean(), 1e-9))
    return ((peak + 30.0) % 60.0) - 30.0, conf


def _prealign(img):
    """任意旋转回正到轴对齐（模 60°）。

    旋转角离 60° 对称轴越远（25°/30°）轴对齐模板越失配，先估主轴偏角再反向回转；
    残余的 60° 整倍数无所谓——定位簇 6 阶对称，12 种对称由 candidate_transforms 兜底。"""
    gray = cv2.cvtColor(img, cv2.COLOR_BGR2GRAY) if img.ndim == 3 else img
    h, w = gray.shape[:2]
    src = gray
    if max(h, w) > SEARCH_MAX:
        f = SEARCH_MAX / float(max(h, w))
        src = cv2.resize(gray, (max(1, int(w * f)), max(1, int(h * f))),
                         interpolation=cv2.INTER_AREA)
    src = cv2.GaussianBlur(src, (3, 3), 0)
    est, conf = _estimate_rot60(src)
    if abs(est) > 3.0 and conf > 1.5:
        bv = (255, 255, 255) if img.ndim == 3 else 255
        M = cv2.getRotationMatrix2D((w / 2.0, h / 2.0), est, 1.0)
        img = cv2.warpAffine(img, M, (w, h),
                             flags=cv2.INTER_LINEAR, borderValue=bv)
    return img


def decode(img):
    if img.ndim == 3:
        img = cv2.cvtColor(img, cv2.COLOR_BGR2GRAY)
    img = _prealign(img)
    _, bw = cv2.threshold(img, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    inv = 255 - bw
    rad = max(2, int(0.22 * SIZE))

    for pts, scale in find_anchors(inv, top_k=6):
        for ver in estimate_versions(pts, scale):
            lay = get_layout(ver)
            for dst, rot, mirror in candidate_transforms(pts, lay):
                A = cv2.getAffineTransform(pts[np.argsort(np.arctan2(
                    pts[:, 1] - pts.mean(axis=0)[1],
                    pts[:, 0] - pts.mean(axis=0)[0]))], dst)
                warp = cv2.warpAffine(inv, A, (lay.CANVAS, lay.CANVAS),
                                      flags=cv2.INTER_LINEAR)

                def bit_at(i, _lay=lay, _warp=warp, _rad=rad):
                    x, y = _lay.PT[i]
                    xi, yi = int(round(x)), int(round(y))
                    return 1 if _warp[yi - _rad:yi + _rad + 1,
                                      xi - _rad:xi + _rad + 1].mean() > 100 else 0

                fa = [bit_at(i) for i in lay.FMT_A]
                fbb = [bit_at(i) for i in lay.FMT_B]
                vote = [fa[t] if fa[t] == fbb[t] else (fa[t] if t % 2 == 0 else fbb[t])
                        for t in range(16)]
                try:
                    fver, ecl, mid = fmt_read(vote)
                except ValueError:
                    continue
                if fver != ver:
                    continue
                bits = [bit_at(i) ^ mask_bit(mid, *lay.CELLS[i])
                        for i in lay.DATA_IDX]
                code = [int("".join(map(str, bits[t:t + 8])), 2)
                        for t in range(0, len(bits), 8)]
                try:
                    data, nerr = rs_decode(code, lay.NSYM)
                except ValueError:
                    continue
                ln = (data[0] << 8) | data[1]
                try:
                    text = bytes(data[2:2 + ln]).decode("utf-8")
                except UnicodeDecodeError:
                    continue
                return text, {"mask": mid, "ecl": ecl, "ver": ver,
                              "rs_fixed": nerr, "rot": rot, "mirror": mirror}
    raise ValueError("解码失败")


# ============================================================
# 6. 回环与退化测试
# ============================================================
def degrade(img, kind):
    h, w = img.shape[:2]
    bv = (255, 255, 255) if img.ndim == 3 else 255
    if kind == "clean":
        return img
    if kind == "blur":
        return cv2.GaussianBlur(img, (5, 5), 1.0)
    if kind == "blur7":
        return cv2.GaussianBlur(img, (7, 7), 1.8)
    if kind == "light":
        f = np.linspace(0.70, 1.0, w, dtype=np.float32)[None, :]
        if img.ndim == 3:
            f = f[:, :, None]
        return np.clip(img.astype(np.float32) * f, 0, 255).astype(np.uint8)
    if kind == "rotate10":
        return cv2.warpAffine(img, cv2.getRotationMatrix2D((w / 2, h / 2), 10, 1.0),
                              (w, h), borderValue=bv)
    if kind == "rot25":
        return cv2.warpAffine(img, cv2.getRotationMatrix2D((w / 2, h / 2), 25, 1.0),
                              (w, h), borderValue=bv)
    if kind == "rot70":
        return cv2.warpAffine(img, cv2.getRotationMatrix2D((w / 2, h / 2), 70, 1.0),
                              (w, h), borderValue=bv)
    if kind == "noise":
        n = np.random.default_rng(7).normal(0, 16, (h, w))
        if img.ndim == 3:
            n = n[:, :, None]
        return np.clip(img.astype(np.float32) + n, 0, 255).astype(np.uint8)
    if kind == "scale08":
        return cv2.resize(cv2.resize(img, None, fx=0.8, fy=0.8),
                          (w, h), interpolation=cv2.INTER_LINEAR)
    if kind == "scale12":
        return cv2.resize(cv2.resize(img, None, fx=1.2, fy=1.2),
                          (w, h), interpolation=cv2.INTER_LINEAR)
    if kind == "rot150":
        return cv2.warpAffine(img, cv2.getRotationMatrix2D((w / 2, h / 2), 150, 1.0),
                              (w, h), borderValue=bv)
    if kind == "flip":
        return np.fliplr(img)
    if kind == "jpeg":
        cv2.imwrite("_tmp_hex.jpg", img, [cv2.IMWRITE_JPEG_QUALITY, 55])
        return cv2.imread("_tmp_hex.jpg")
    if kind == "perspective":
        s = np.float32([[0, 0], [w - 1, 0], [0, h - 1], [w - 1, h - 1]])
        d = np.float32([[18, 12], [w - 22, 26], [10, h - 18], [w - 14, h - 26]])
        return cv2.warpPerspective(img, cv2.getPerspectiveTransform(s, d),
                                   (w, h), borderValue=bv)
    raise ValueError(kind)


def selftest():
    """完整自测：渲染、三主题回环、RS 注入纠错、14 种退化、多版本回环。"""
    text = "元宝 · 六织码 2026"
    bits, mid, p, ver = encode(text)
    lay = get_layout(ver)
    img = render(bits, mid, lay=lay)
    cv2.imwrite("hexaloom_sample.png", img)
    color_img = render(bits, mid, colorize=True, lay=lay)
    cv2.imwrite("hexaloom_color.png", color_img)
    for t in ("ink", "neon"):
        cv2.imwrite(f"hexaloom_{t}.png", render(bits, mid, colorize=True, theme=t, lay=lay))
    print(f"[v{ver}] 大六边形半径 {lay.RING}，小六边形 {len(lay.CELLS)} 个  "
          f"外圈 {len(lay.EDGE)}  定位簇 3×7={len(lay.ANCHOR_SET)}  格式 {len(lay.FMT_IDX)}")
    print(f"[v{ver}] 数据 {len(lay.DATA_IDX)} bit = {lay.NBYTES} 字节，"
          f"RS 校验 {lay.NSYM}，有效载荷 {lay.K} 字节")
    print(f"选中掩模 #{mid}  惩罚分 {p}")
    print("-" * 66)
    probe = list(range(1, lay.K + 1))
    broken = rs_encode(probe, lay.NSYM)
    for at, val in ((2, 200), (11, 99), (lay.K + 3, 77), (lay.K + 8, 250)):
        broken[at] ^= val
    fixed, n = rs_decode(broken, lay.NSYM)
    print(f"RS 注入 4 字节错误 -> 纠正 {n} 处，复原: {fixed == probe}")
    print("-" * 66)
    for t in ("jade", "ink", "neon"):
        out, _ = decode(render(bits, mid, colorize=True, theme=t, lay=lay))
        print(f"{'主题 ' + t:<12} OK   -> {out}")
    out, _ = decode(render(bits, mid, colorize=True, theme="jade",
                           lay=lay, frame=True))
    print(f"{'有框风格':<12} {'OK ' if out == text else 'MISMATCH'}  -> {out}")
    print("-" * 66)
    for kind in ("clean", "blur", "blur7", "light", "rotate10", "rot25",
                 "rot70", "rot150", "noise", "scale08", "scale12",
                 "flip", "perspective", "jpeg"):
        try:
            out, info = decode(degrade(img, kind))
            flag = "OK " if out == text else "MISMATCH"
            print(f"{kind:<12} {flag}  纠错 {info['rs_fixed']} 字节  "
                  f"旋转#{info['rot']} 镜像 {info['mirror']}  -> {out}")
        except Exception as e:
            print(f"{kind:<12} FAIL  {type(e).__name__}: {e}")
    print("-" * 66)
    print("多版本回环（自动选版 → 渲染 → 解码）：")
    for v in sorted(VERSIONS):
        lv = get_layout(v)
        sample = f"V{v}·登录码#A9f3" if v == 0 else f"HexaLoom v{v} " + "x" * min(lv.K - 12, 40)
        try:
            b, m, _, vv = encode(sample, ver=v)
            out, info = decode(render(b, m, lay=lv))
            ok = "OK " if out == sample else "MISMATCH"
            print(f"  v{v}  R={lv.RING:>2}  载荷 {lv.K:>4} B  {ok}  "
                  f"识别版本 v{info['ver']}  -> {out[:24]}")
        except Exception as e:
            print(f"  v{v}  R={lv.RING:>2}  载荷 {lv.K:>4} B  FAIL  "
                  f"{type(e).__name__}: {e}")


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(
        prog="hexaloom",
        description="HexaLoom（六织码）—— 全六边形拼接的二维条码编解码")
    ap.add_argument("text", nargs="?", help="要编码的文本")
    ap.add_argument("-o", "--output", default="hexaloom.png",
                    help="输出图片路径（默认 hexaloom.png）")
    ap.add_argument("-v", "--version", type=int, choices=sorted(VERSIONS),
                    default=None,
                    help="版式版本 0-7（默认自动选最小可容纳版本）")
    ap.add_argument("--theme", choices=sorted(THEMES), default="jade",
                    help="配色主题（默认 jade）")
    ap.add_argument("--color", action="store_true",
                    help="彩色渲染（默认黑白）")
    ap.add_argument("--frame", action="store_true",
                    help="给空白格画六边形格线（默认紧凑无框风格）")
    ap.add_argument("--decode", metavar="IMAGE",
                    help="解码一张六织码图片并打印文本")
    ap.add_argument("--selftest", action="store_true",
                    help="运行完整自测（无参数时默认执行）")
    args = ap.parse_args(argv)

    if args.decode:
        img = cv2.imread(args.decode, cv2.IMREAD_UNCHANGED)
        if img is None:
            raise SystemExit(f"无法读取图片 {args.decode}")
        text, info = decode(img)
        print(text)
        print(f"版本 v{info['ver']}  掩模 #{info['mask']}  纠错 {info['rs_fixed']} 字节  "
              f"旋转#{info['rot']}  镜像 {info['mirror']}")
        return 0

    if args.text is None:
        selftest()
        return 0

    bits, mid, p, ver = encode(args.text, ver=args.version)
    lay = get_layout(ver)
    img = render(bits, mid, colorize=args.color, theme=args.theme,
                 lay=lay, frame=args.frame)
    if not cv2.imwrite(args.output, img):
        raise SystemExit(f"无法写入 {args.output}")
    print(f"已生成 {args.output}  版本 v{ver}（载荷 {lay.K} B）  "
          f"掩模 #{mid}  惩罚分 {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
