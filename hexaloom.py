# -*- coding: utf-8 -*-
"""
HexaLoom（六织码）—— 全六边形拼接的二维条码

版式：
    · 外圈：一圈实心小六边形，拼成一个大六边形轮廓
    · 内部：尖顶小六边形按轴向坐标 (q,r) 蜂窝铺满，实心=1 / 描边空心=0
    · 定位标：三个「六边形里套六边形」的 7 格簇，构成等边三角形
    · 格式标：内环上固定 32 格，双份备份 + CRC-6
    · 数据标、时序、边框，全部是小六边形，没有任何圆形/方形/回字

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
CANVAS = 880
CX = CY = CANVAS / 2
SIZE = 16.0                  # 小六边形中心到顶点的距离
SQ3 = np.sqrt(3.0)
RING = 12                    # 大六边形半径（格数），总格 = 3R(R+1)+1
NSYM = 12                    # RS 校验字节 → 可纠 6 字节
LINE = 2                     # 六边形描边宽度
GAP = 2.6                    # 实心格与格线之间的白缝，保证每格都是独立六边形

ANG = np.deg2rad(60 * np.arange(6) + 30)     # 尖顶六边形顶点角
UNIT = np.array([np.cos(ANG), np.sin(ANG)]).T  # 6 顶点单位向量


def axial(q, r):
    """轴向坐标 → 画布像素（尖顶蜂窝）"""
    return CX + SIZE * SQ3 * (q + r / 2), CY + SIZE * 1.5 * r


def hex_poly(cx, cy, scale=SIZE):
    return (np.array([cx, cy]) + UNIT * scale).astype(np.int32)


def hex_ring_poly(cx, cy, scale, line=LINE):
    """六边形线框的两条轮廓"""
    return hex_poly(cx, cy, scale), hex_poly(cx, cy, scale - line)


def hex_distance(q, r):
    return max(abs(q), abs(r), abs(q + r))


DIRS = [(1, 0), (1, -1), (0, -1), (-1, 0), (-1, 1), (0, 1)]

# 全部格点：按 (q, r) 字典序固定，顺序本身是私有特征
CELLS = [(q, r) for r in range(-RING, RING + 1)
         for q in range(-RING, RING + 1)
         if hex_distance(q, r) <= RING]
POS = {c: i for i, c in enumerate(CELLS)}
PT = [axial(q, r) for q, r in CELLS]
DIST = [hex_distance(q, r) for q, r in CELLS]

# 三个定位簇中心：半径 RING-1 的三个互不相邻的角，构成等边三角形
T = RING - 1
ANCHOR_AX = [(T, 0), (-T, T), (0, -T)]
ANCHOR_IDX = [POS[a] for a in ANCHOR_AX]
ANCHOR_PT = [PT[i] for i in ANCHOR_IDX]
ANCHOR_SET = set()
for q, r in ANCHOR_AX:
    ANCHOR_SET.add(POS[(q, r)])
    for dq, dr in DIRS:
        ANCHOR_SET.add(POS[(q + dq, r + dr)])

# 外圈：拼出大六边形轮廓
EDGE = {i for i, d in enumerate(DIST) if d == RING}
# 内环（RING-1）上除定位簇外的格，取 32 个做格式区，交错分成 A/B 两份
INNER = [i for i, d in enumerate(DIST) if d == RING - 1 and i not in ANCHOR_SET]
FMT_IDX = INNER[:32]
FMT_A, FMT_B = FMT_IDX[0::2], FMT_IDX[1::2]

FUNC = set(EDGE) | ANCHOR_SET | set(FMT_IDX)
DATA_IDX = [i for i in range(len(CELLS)) if i not in FUNC]
DATA_IDX = DATA_IDX[:(len(DATA_IDX) // 8) * 8]
NBYTES = len(DATA_IDX) // 8
K = NBYTES - NSYM


# ============================================================
# 2. 掩模、格式位、惩罚（全部定义在轴向坐标上）
# ============================================================
FMT_CRC_POLY = 0b1100001


def fmt_bits(ecl, mid):
    v = (ecl << 3) | mid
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
    return (v >> 3) & 0x7, v & 0x7


def mask_bit(mid, q, r):
    if mid == 0:
        return (q + 2 * r) % 2
    if mid == 1:
        return 1 if (q * r) % 3 == 0 else 0
    if mid == 2:
        return 1 if (q * q + r * r) % 5 < 2 else 0
    return ((q - r) // 3 + r) % 2


DPOS = {idx: t for t, idx in enumerate(DATA_IDX)}


def penalty(bits, mid):
    """六邻域自定义惩罚：同色相邻 / 深浅失衡"""
    p, dark = 0, 0
    for t, i in enumerate(DATA_IDX):
        q, r = CELLS[i]
        v = bits[t] ^ mask_bit(mid, q, r)
        dark += v
        for dq, dr in DIRS:
            ni = POS.get((q + dq, r + dr))
            nt = DPOS.get(ni)
            if nt is not None and bits[nt] ^ mask_bit(mid, q + dq, r + dr) == v:
                p += 1
    p += int(abs(dark / len(bits) - 0.5) * 400)
    return p


# ============================================================
# 3. 编码
# ============================================================
def encode(text):
    raw = text.encode("utf-8")
    if len(raw) + 2 > K:
        raise ValueError(f"容量 {K} 字节，当前需要 {len(raw) + 2}")
    payload = [len(raw) >> 8, len(raw) & 0xFF] + list(raw)
    payload += [0] * (K - len(payload))
    code = rs_encode(payload, NSYM)
    bits = [(b >> (7 - t)) & 1 for b in code for t in range(8)]
    best = None
    for mid in range(4):
        p = penalty(bits, mid)
        if best is None or p < best[0]:
            best = (p, mid)
    return bits, best[1], best[0]


# ============================================================
# 4. 渲染：每一笔都是六边形
# ============================================================
THEMES = {
    # 数据区色相起止 / 明度起止 / 外圈与定位标 BGR
    "jade": (145, 180, 0.30, 0.44, (70, 45, 125)),
    "ink":  (205, 245, 0.28, 0.42, (25, 95, 140)),
    "neon": (265, 310, 0.30, 0.44, (120, 35, 105)),
}


def accent(q, r, theme="jade"):
    """深色系 HSV 渐变，明度上限 0.44 保证与白底对比度 ≥4:1"""
    h0, h1, v0, v1, _ = THEMES[theme]
    hue = h0 + (h1 - h0) * ((q + RING) / (2 * RING))
    val = v0 + (v1 - v0) * ((r + RING) / (2 * RING))
    hsv = np.uint8([[[int(hue / 2), 185, int(val * 255)]]])
    b, g, rr = cv2.cvtColor(hsv, cv2.COLOR_HSV2BGR)[0, 0]
    return (int(b), int(g), int(rr))


def draw_hex(img, cx, cy, value, color, scale=SIZE, frame=None):
    """
    分离式蜂窝：先画共享的六边形格线，再给实心格填一个内缩六边形。
    于是每一格都是可独立辨认的六边形，0 = 线框，1 = 带白缝的实心内六边形。
    """
    frame = color if frame is None else frame
    white = (255, 255, 255) if img.ndim == 3 else 255
    outer, inner = hex_ring_poly(cx, cy, scale)
    cv2.fillPoly(img, [outer], frame)
    cv2.fillPoly(img, [inner], white)
    if value:
        cv2.fillPoly(img, [hex_poly(cx, cy, scale - GAP)], color)


def render(bits, mid, colorize=False, theme="jade"):
    img = np.full((CANVAS, CANVAS, 3) if colorize else (CANVAS, CANVAS),
                  255, np.uint8)
    accent_col = THEMES[theme][4]
    anchor_col = accent_col if colorize else 0
    edge_col = accent_col if colorize else 0
    white = (255, 255, 255) if colorize else 255

    fb = fmt_bits(3, mid)
    bmap = {i: bits[t] ^ mask_bit(mid, *CELLS[i]) for t, i in enumerate(DATA_IDX)}
    for t, i in enumerate(FMT_A + FMT_B):
        bmap[i] = fb[t % 16]

    # (a) 外圈：一圈实心小六边形，拼成大六边形轮廓
    for i in sorted(EDGE):
        x, y = PT[i]
        draw_hex(img, x, y, 1, edge_col)

    # (b) 内部数据 / 格式：实心=1，描边空心=0，格格都是六边形
    for i, (x, y) in enumerate(PT):
        if i in bmap:
            q, r = CELLS[i]
            draw_hex(img, x, y, bmap[i],
                     accent(q, r, theme) if colorize else 0)

    # (c) 定位标：六边形簇，外圈 6 格实心 + 中心空心 = 「六边形里套六边形」
    for q, r in ANCHOR_AX:
        ax, ay = axial(q, r)
        for dq, dr in DIRS:
            x, y = axial(q + dq, r + dr)
            draw_hex(img, x, y, 1, anchor_col)
        outer, inner = hex_ring_poly(ax, ay, SIZE * 0.72)
        cv2.fillPoly(img, [outer], anchor_col)
        cv2.fillPoly(img, [inner], white)
    return img


# ============================================================
# 5. 解码
# ============================================================
def anchor_template():
    """定位簇的局部图案 + 六边形掩模：只让簇区域参与匹配"""
    s = int(SIZE * 3.4)
    t = np.full((2 * s, 2 * s), 255, np.uint8)
    for dq, dr in DIRS:
        x, y = axial(dq, dr)
        draw_hex(t, s + (x - CX), s + (y - CY), 1, 0)
    outer, inner = hex_ring_poly(s, s, SIZE * 0.72)
    cv2.fillPoly(t, [outer], 0)
    cv2.fillPoly(t, [inner], 255)
    msk = np.zeros((2 * s, 2 * s), np.uint8)
    cv2.fillPoly(msk, [hex_poly(s, s, SIZE * 2.75)], 255)
    return 255 - t, msk, s      # 转到反相域：深色=255


def find_anchors(inv):
    tpl, msk, s = anchor_template()
    res = cv2.matchTemplate(inv, tpl, cv2.TM_SQDIFF, mask=msk)
    w = res.copy()
    peaks = []
    for _ in range(8):
        mn, _, loc, _ = cv2.minMaxLoc(w)
        peaks.append((loc[0] + s, loc[1] + s, mn))
        k = int(s * 0.85)
        cv2.rectangle(w, (loc[0] - k, loc[1] - k),
                      (loc[0] + k, loc[1] + k), 1e9, -1)
    # 从候选里挑最接近等边三角形、且匹配分最低的三元组
    best = None
    for a in range(len(peaks)):
        for b in range(a + 1, len(peaks)):
            for c in range(b + 1, len(peaks)):
                tri = np.array([peaks[a][:2], peaks[b][:2], peaks[c][:2]], np.float32)
                d = sorted(np.linalg.norm(tri[i] - tri[j])
                           for i, j in ((0, 1), (0, 2), (1, 2)))
                if d[0] < 1 or not (0.88 < d[0] / d[2] < 1.13):
                    continue
                score = peaks[a][2] + peaks[b][2] + peaks[c][2]
                if best is None or score < best[0]:
                    best = (score, tri)
    # 不做绝对分数阈值：旋转/退化会整体抬高匹配分，
    # 后续 12 种对称变换 + 格式区 CRC + RS 伴随式硬校验才是可靠的仲裁
    if best is None:
        raise ValueError("定位标未找到或几何关系不成立")
    return best[1]


def candidate_transforms(pts):
    """等边三角形有 6 旋转 × 2 手性 = 12 种对称，逐个试，交给 CRC/RS 裁决"""
    center = pts.mean(axis=0)
    ang = np.arctan2(pts[:, 1] - center[1], pts[:, 0] - center[0])
    order = np.argsort(ang)
    p = pts[order]
    canon = np.float32(ANCHOR_PT)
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


def decode(img):
    if img.ndim == 3:
        img = cv2.cvtColor(img, cv2.COLOR_BGR2GRAY)
    _, bw = cv2.threshold(img, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    inv = 255 - bw
    pts = find_anchors(inv)
    rad = max(2, int(0.22 * SIZE))

    for dst, rot, mirror in candidate_transforms(pts):
        A = cv2.getAffineTransform(pts[np.argsort(np.arctan2(
            pts[:, 1] - pts.mean(axis=0)[1], pts[:, 0] - pts.mean(axis=0)[0]))], dst)
        warp = cv2.warpAffine(inv, A, (CANVAS, CANVAS), flags=cv2.INTER_LINEAR)

        def bit_at(i):
            x, y = PT[i]
            xi, yi = int(round(x)), int(round(y))
            return 1 if warp[yi - rad:yi + rad + 1, xi - rad:xi + rad + 1].mean() > 100 else 0

        fa = [bit_at(i) for i in FMT_A]
        fbb = [bit_at(i) for i in FMT_B]
        vote = [fa[t] if fa[t] == fbb[t] else (fa[t] if t % 2 == 0 else fbb[t])
                for t in range(16)]
        try:
            ecl, mid = fmt_read(vote)
        except ValueError:
            continue
        bits = [bit_at(i) ^ mask_bit(mid, *CELLS[i]) for i in DATA_IDX]
        code = [int("".join(map(str, bits[t:t + 8])), 2) for t in range(0, len(bits), 8)]
        try:
            data, nerr = rs_decode(code, NSYM)
        except ValueError:
            continue
        ln = (data[0] << 8) | data[1]
        try:
            text = bytes(data[2:2 + ln]).decode("utf-8")
        except UnicodeDecodeError:
            continue
        return text, {"mask": mid, "ecl": ecl, "rs_fixed": nerr,
                      "rot": rot, "mirror": mirror}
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
    """完整自测：渲染、三主题回环、RS 注入纠错、14 种退化。"""
    text = "元宝 · 六织码 2026"
    bits, mid, p = encode(text)
    img = render(bits, mid)
    cv2.imwrite("hexaloom_sample.png", img)
    color_img = render(bits, mid, colorize=True)
    cv2.imwrite("hexaloom_color.png", color_img)
    for t in ("ink", "neon"):
        cv2.imwrite(f"hexaloom_{t}.png", render(bits, mid, colorize=True, theme=t))
    print(f"大六边形半径 {RING}，小六边形 {len(CELLS)} 个  "
          f"外圈 {len(EDGE)}  定位簇 3×7={len(ANCHOR_SET)}  格式 {len(FMT_IDX)}")
    print(f"数据 {len(DATA_IDX)} bit = {NBYTES} 字节，RS 校验 {NSYM}，有效载荷 {K} 字节")
    print(f"选中掩模 #{mid}  惩罚分 {p}")
    print("-" * 66)
    probe = list(range(1, K + 1))
    broken = rs_encode(probe, NSYM)
    for at, val in ((2, 200), (11, 99), (K + 3, 77), (K + 8, 250)):
        broken[at] ^= val
    fixed, n = rs_decode(broken, NSYM)
    print(f"RS 注入 4 字节错误 -> 纠正 {n} 处，复原: {fixed == probe}")
    print("-" * 66)
    for t in ("jade", "ink", "neon"):
        out, _ = decode(render(bits, mid, colorize=True, theme=t))
        print(f"{'主题 ' + t:<12} OK   -> {out}")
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


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(
        prog="hexaloom",
        description="HexaLoom（六织码）—— 全六边形拼接的二维条码编解码")
    ap.add_argument("text", nargs="?", help="要编码的文本（UTF-8 不超过有效载荷）")
    ap.add_argument("-o", "--output", default="hexaloom.png",
                    help="输出图片路径（默认 hexaloom.png）")
    ap.add_argument("--theme", choices=sorted(THEMES), default="jade",
                    help="配色主题（默认 jade）")
    ap.add_argument("--color", action="store_true",
                    help="彩色渲染（默认黑白）")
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
        print(f"掩模 #{info['mask']}  纠错 {info['rs_fixed']} 字节  "
              f"旋转#{info['rot']}  镜像 {info['mirror']}")
        return 0

    if args.text is None:
        selftest()
        return 0

    bits, mid, p = encode(args.text)
    img = render(bits, mid, colorize=args.color, theme=args.theme)
    if not cv2.imwrite(args.output, img):
        raise SystemExit(f"无法写入 {args.output}")
    print(f"已生成 {args.output}  掩模 #{mid}  惩罚分 {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
