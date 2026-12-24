#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
schematic.py —— 敲除设计模式图（内嵌 SVG，配色 A / 莫兰迪藏青）  v1.6

画什么：
  * 一条横线 = 基因组区间（目标基因 ±5 kb），端点标绝对坐标
  * 方块 + 尖头 = 基因：5′ 端圆角、3′ 端尖头，箭头方向 = 转录方向；
    目标基因深藏青且更高，邻居浅灰蓝；lncRNA 基因虚线灰紫并标 lncRNA；
    已忽略基因浅灰虚线幽灵框并标 (已忽略)；窄基因的名字自动上移
  * 真实重叠不再横向推开隐藏，而是错层显示并标「重叠 N bp」
  * 8 条引物 = 带箭头的直线：起点 = 引物 5′ 端，尖端 = 延伸方向；
    2R/3F 若伸入基因内部：整条转砖红，标签后加实心圆点 ●
  * 失败模式图 build_failed(R)：同配色展示目标基因、阻挡邻居/lncRNA、
    失败搜索窗口、最近空位及底部简洁原因说明框

为什么自己拼字符串：不引第三方库，两个平台的打包体积不变，页面里直接内嵌。
"""

import html

# ---- 版式常量（改这里就能调版面）----
W_PX, H_PX, H_FAIL = 1000, 310, 358
X0, X1 = 72, 928                 # 坐标轴左右端
Y_AXIS = 162                     # 基因组横线
H_T, H_N = 26, 18                # 目标基因 / 邻居方块高度
FONT = ("'Helvetica Neue',Helvetica,Arial,'PingFang SC','Hiragino Sans GB',"
        "'Microsoft YaHei',sans-serif")

# 配色 A（低饱和莫兰迪）：目标基因深藏青、邻居灰蓝、正向低饱和绿、反向赭、伸入/失败砖红
C_TGT, C_TGT_T = "#2C4457", "#FFFFFF"
C_NEI, C_NEI_T = "#C8D3DA", "#33434E"
C_LNC, C_LNC_S, C_LNC_T = "#E8E4F0", "#7E7499", "#544A6E"
C_IGN, C_IGN_S, C_IGN_T = "#F4F6F8", "#AEB9C2", "#8B98A3"
C_BLK, C_BLK_S = "#F7E5E5", "#B56A6A"
C_UTR = "#DCE7E3"
C_FWD, C_REV, C_INS = "#4A7F63", "#A9704A", "#9C4B4B"
C_AXIS, C_TICK, C_TEXT, C_DIM, C_DASH = (
    "#93A2AC", "#5C6B75", "#1B2C34", "#6B7C86", "#BCC7CE")

# ---- 字宽表（Helvetica/Arial 的 advance width，单位 1/1000 em）----
# 用来判断基因名放不放得进方块；比"每字 N px"准得多，中文字按 1 em。
_AW = {"A": 667, "B": 667, "C": 722, "D": 722, "E": 667, "F": 611, "G": 778, "H": 722,
       "I": 278, "J": 500, "K": 667, "L": 556, "M": 833, "N": 722, "O": 778, "P": 667,
       "Q": 778, "R": 722, "S": 667, "T": 611, "U": 722, "V": 667, "W": 944, "X": 667,
       "Y": 667, "Z": 611, " ": 278, ",": 278, ".": 278, ":": 278, "-": 333, "–": 556,
       "°": 400, "%": 889, "|": 260, "±": 584, "−": 584}
for _d in "0123456789":
    _AW[_d] = 556
_AW.update({"a": 556, "b": 556, "c": 500, "d": 556, "e": 556, "f": 278, "g": 556,
            "h": 556, "i": 222, "j": 222, "k": 500, "l": 222, "m": 833, "n": 556,
            "o": 556, "p": 556, "q": 556, "r": 333, "s": 500, "t": 278, "u": 556,
            "v": 500, "w": 722, "x": 500, "y": 500, "z": 500})


def _tw(text, size, bold=False):
    """粗估文字宽度（px）；中文按 1 em，拉丁按字宽表，粗体再多 6%。"""
    u = sum(_AW.get(ch, 1000 if ord(ch) > 0x2E80 else 556) for ch in str(text))
    return u / 1000.0 * size * (1.06 if bold else 1.0)


def _e(s):
    return html.escape(str(s), quote=True)


def _kb(n):
    return ("%.1f kb" % (n / 1000.0)) if n >= 1000 else ("%d bp" % n)


def _pos(n):
    """坐标轴端点：73.6 kb / 6,838 kb"""
    if n >= 100000:
        return "{:,} kb".format(int(round(n / 1000.0)))
    return ("{:.1f} kb".format(n / 1000.0)) if n >= 1000 else ("%d bp" % n)


def _num(n):
    return "{:,}".format(int(round(n)))


class _Band(object):
    """把标签分到几行里，互不重叠（简单避让，结果稳定）"""

    def __init__(self, rows):
        self.rows = [[] for _ in range(rows)]

    def put(self, a, b, pad=26):
        for i, occ in enumerate(self.rows):
            if all(b + pad <= x0 or a >= x1 + pad for (x0, x1) in occ):
                occ.append((a, b))
                return i
        self.rows[-1].append((a, b))
        return len(self.rows) - 1


def _gene_path(x1, x2, y, h, minus):
    """基因块：5′ 端圆角、3′ 端尖头。

    注意：不能用一个 A 弧跨满整条端边——半径 4 远小于边长 h 时，SVG 会把半径
    放大成 h/2 的半圆，小基因就被画成「胶囊/透镜」。这里用「竖边 + 两个四分之一
    圆角」，小基因自动退化成直边，形状永远是方块 + 尖头。
    """
    yc = y + h / 2.0
    y2 = y + h
    w = max(14.0, x2 - x1)
    ah = min(14.0, max(7.0, w * 0.42))       # 尖头长度
    if ah > w - 10:
        ah = max(6.0, w - 10)
    body = w - ah
    r = min(4.0, (body - 2.0) / 2.0) if body >= 8 else 0.0
    if r < 0.6:
        r = 0.0
    if minus:                                 # 5′ 在右，3′ 尖头朝左
        d = "M%.1f %.1f L%.1f %.1f L%.1f %.1f " % (x1 + ah, y, x1, yc, x1 + ah, y2)
        if r:
            d += ("H%.1f A%.1f %.1f 0 0 1 %.1f %.1f V%.1f A%.1f %.1f 0 0 1 %.1f %.1f Z"
                  % (x2 - r, r, r, x2, y2 - r, y + r, r, r, x2 - r, y))
        else:
            d += "H%.1f V%.1f H%.1f Z" % (x2, y, x1 + ah)
        return d
    d = "M%.1f %.1f H%.1f L%.1f %.1f L%.1f %.1f " % (x1 + r, y, x2 - ah, x2, yc, x2 - ah, y2)
    if r:
        d += ("H%.1f A%.1f %.1f 0 0 1 %.1f %.1f V%.1f A%.1f %.1f 0 0 1 %.1f %.1f Z"
              % (x1 + r, r, r, x1, y2 - r, y + r, r, r, x1 + r, y))
    else:
        d += "H%.1f V%.1f Z" % (x1, y)
    return d


def _arrow(x5, y, d, col, ln=20):
    """一条带箭头的直线：起点 x5 = 引物 5′ 端，尖端方向 = 延伸方向 d(±1)"""
    xt = x5 + d * ln
    pts = "%.1f,%.1f %.1f,%.1f %.1f,%.1f" % (xt, y, xt - d * 7.0, y - 4.6,
                                             xt - d * 7.0, y + 4.6)
    return ('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="2.6" '
            'stroke-linecap="round"/><polygon points="%s" fill="%s"/>'
            % (x5, y, xt - d * 3.5, y, col, pts, col))


def _draw_genes(add, genes, lo, hi, X, y_axis=Y_AXIS, blocker_set=None):
    """绘制目标基因及邻居基因；重叠基因自动错层而不横向推开，保留真实重叠关系。"""
    blocker_set = blocker_set or set()
    above = _Band(2)
    # 目标基因先放中心轴，其余基因若与已放基因在基因组坐标上真实重叠，则略微错开显示
    placed_non_me = []
    # 先绘制邻基因的 UTR 淡底带，提示软避让敏感区
    for g in genes:
        if g.get("me") or g.get("ignored"):
            continue
        for us, ue in (g.get("utr") or []):
            ux1, ux2 = X(max(us, lo)), X(min(ue, hi))
            if ux2 - ux1 >= 1.5:
                add('<rect x="%.1f" y="%.1f" width="%.1f" height="6" rx="1.5" fill="%s" opacity="0.9"/>'
                    % (ux1, y_axis - 3, ux2 - ux1, C_UTR))

    # 绘制顺序：先邻基因，最后目标基因（除非有重叠邻基因需突出显示）
    ordered = sorted(genes, key=lambda g: (1 if g.get("me") else (0 if g["gene"] not in blocker_set else 2), g["start"]))
    target = next((g for g in genes if g.get("me")), None)
    for g in ordered:
        x1, x2 = X(max(g["start"], lo)), X(min(g["end"], hi))
        w = max(14.0, x2 - x1)
        if x2 - x1 < 14.0:
            cx0 = (x1 + x2) / 2.0
            x1, x2 = cx0 - 7.0, cx0 + 7.0
        me = bool(g.get("me"))
        ign = bool(g.get("ignored"))
        is_lnc = bool(g.get("is_lnc"))
        is_blk = (not me) and (g["gene"] in blocker_set) and (not ign)
        h = H_T if me else H_N
        y = y_axis - h / 2.0
        # 真实重叠处理：与目标基因重叠的邻基因向上/下错开半层，清楚展示重叠部分
        ov_tgt = (not me and target is not None and
                  g["end"] >= target["start"] and g["start"] <= target["end"])
        if ov_tgt:
            y = y_axis - h - 18 if is_blk or is_lnc else y_axis + 16
        elif not me:
            for px1, px2 in placed_non_me:
                if not (x2 <= px1 + 1 or x1 >= px2 - 1):
                    y = y_axis + 16 if y == y_axis - h / 2.0 else y_axis - h - 16
                    break
            placed_non_me.append((x1, x2))

        if me:
            fill, stroke, sw, dash, tcol = C_TGT, "#FFFFFF", 1.4, "", C_TGT_T
        elif ign:
            fill, stroke, sw, dash, tcol = C_IGN, C_IGN_S, 1.2, ' stroke-dasharray="3 2.5"', C_IGN_T
        elif is_blk:
            fill, stroke, sw, dash, tcol = C_BLK, C_INS, 1.5, (' stroke-dasharray="4 2.5"' if is_lnc else ""), C_INS
        elif is_lnc:
            fill, stroke, sw, dash, tcol = C_LNC, C_LNC_S, 1.2, ' stroke-dasharray="3.5 2.5"', C_LNC_T
        else:
            fill, stroke, sw, dash, tcol = C_NEI, "#FFFFFF", 1.4, "", C_NEI_T

        lbl_tip = g["gene"]
        if ign:
            lbl_tip += "（已忽略）"
        elif is_lnc:
            lbl_tip += "（lncRNA）"
        elif g.get("has_lnc"):
            lbl_tip += "（含 lncRNA 异构体）"
        add('<g><title>%s  %s–%s (%s)</title>' % (_e(lbl_tip), _num(g["start"]), _num(g["end"]), _e(g.get("strand", "."))))
        add('<path d="%s" fill="%s" stroke="%s" stroke-width="%s"%s stroke-linejoin="round"/>'
            % (_gene_path(x1, x2, y, h, g.get("strand") == "-"), fill, stroke, sw, dash))
        name = g["gene"]
        if me:
            name += "  %s bp" % _num(g["end"] - g["start"] + 1)
        elif ign:
            name += " (已忽略)"
        elif is_lnc:
            name += " (lnc)"
        fs = 11.5 if w >= _tw(name, 11.5, me) + (16 if me else 12) else 10.0
        if (not ign) and w >= _tw(name, fs, me) + (12 if me else 8):
            add('<text x="%.1f" y="%.1f" font-size="%s" text-anchor="middle" fill="%s"%s>%s'
                '</text>' % ((x1 + x2) / 2, y + h / 2.0 + 4, fs, tcol,
                             ' font-weight="700"' if me else "", _e(name)))
        else:
            cx = (x1 + x2) / 2.0
            wd = _tw(name, 10.0 if not me else 10.5, me)
            row = above.put(cx - wd / 2, cx + wd / 2, pad=10)
            ly = (y - 6) if ov_tgt and y < y_axis else (y + h + 13 if ov_tgt else (143 - row * 14))
            add('<text x="%.1f" y="%.1f" font-size="%s" text-anchor="middle" fill="%s"%s '
                'stroke="#FFFFFF" stroke-width="2.8" paint-order="stroke">%s</text>'
                % (cx, ly, 10.5 if me else 10.0,
                   C_INS if is_blk else (C_TEXT if me else (C_IGN_T if ign else (C_LNC_T if is_lnc else C_DIM))),
                   ' font-weight="700"' if me or is_blk else "", _e(name)))
        add('</g>')


def _wrap_text(text, max_px, size=11.0):
    """按估算像素宽度简单换行（中文友好的逐字贪心）。"""
    lines, cur = [], ""
    for ch in str(text):
        if ch == "\n":
            lines.append(cur); cur = ""; continue
        if _tw(cur + ch, size) > max_px and cur:
            lines.append(cur); cur = ch
        else:
            cur += ch
    if cur:
        lines.append(cur)
    return lines


def build_failed(R, width=W_PX):
    """风格一致的「无法自动设计」模式图：标明目标基因、阻挡邻居/lncRNA、
    失败搜索窗口、最近空位及底部简洁原因说明。"""
    genes = [g for g in (R.get("neighbors") or [])
             if g["end"] >= R["start"] - 5200 and g["start"] <= R["end"] + 5200]
    if not any(g.get("me") for g in genes):
        genes = [dict(gene=R["gene"], start=R["start"], end=R["end"],
                      strand=R["strand"], gap=0, me=True)]
    fi = R.get("fail_info") or {}
    stage = fi.get("stage") or ""
    overlaps = fi.get("overlaps") or []
    blocker_set = {o["gene"] for o in overlaps}
    blocked = fi.get("blocked_span")

    xs = [g["start"] for g in genes]
    xe = [g["end"] for g in genes]
    if blocked:
        xs.append(blocked[0]); xe.append(blocked[1])
    lo, hi = min(xs), max(xe)
    pad = max(170, int((hi - lo) * 0.035))
    lo = max(1, lo - pad)
    hi += pad
    span = float(hi - lo) or 1.0

    def X(v):
        return min(X1 + 30, max(X0 - 30, X0 + (v - lo) / span * (X1 - X0)))

    o = []
    add = o.append
    add('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" '
        'role="img" font-family="%s" xml:space="preserve">'
        '<rect width="%d" height="%d" fill="#FFFFFF"/>'
        % (W_PX, H_FAIL, width, int(H_FAIL * width / float(W_PX)), FONT, W_PX, H_FAIL))
    add('<title>%s 无法自动设计原因模式图</title>' % _e(R["gene"]))

    # 标题 + 右侧红标
    add('<text x="%d" y="32" font-size="16.5" font-weight="700" fill="%s">%s</text>'
        % (X0, C_TEXT, _e(R["gene"])))
    nx = X0 + _tw(R["gene"], 16.5, True) + 12
    g_len = R.get("gene_len") or (R["end"] - R["start"] + 1)
    meta = " | ".join(["%s:%s–%s" % (_e(R["seqid"]), _num(R["start"]), _num(R["end"])),
                       ("负链 −" if R["strand"] == "-" else "正链 +"),
                       "基因 %s bp" % _num(g_len), "窗口 ±5 kb"])
    add('<text x="%.1f" y="32" font-size="11" fill="%s">%s</text>' % (nx, C_DIM, meta))
    add('<rect x="%d" y="15" width="94" height="22" rx="11" fill="#FDECEC" stroke="#EDC4C6" stroke-width="1"/>'
        % (X1 - 94))
    add('<text x="%d" y="30" font-size="11" font-weight="700" fill="%s" text-anchor="middle">无法自动设计</text>'
        % (X1 - 47, C_INS))

    # 图例
    lx = X1 - 392
    add('<rect x="%d" y="47" width="16" height="11" rx="2" fill="%s"/>' % (lx, C_TGT))
    add('<text x="%d" y="57" font-size="11" fill="%s">目标基因</text>' % (lx + 21, C_DIM))
    add('<rect x="%d" y="47" width="16" height="11" rx="2" fill="%s"/>' % (lx + 80, C_NEI))
    add('<text x="%d" y="57" font-size="11" fill="%s">相邻基因</text>' % (lx + 101, C_DIM))
    add('<rect x="%d" y="47" width="16" height="11" rx="2" fill="%s" stroke="%s" stroke-dasharray="3 2"/>'
        % (lx + 160, C_LNC, C_LNC_S))
    add('<text x="%d" y="57" font-size="11" fill="%s">lncRNA</text>' % (lx + 181, C_DIM))
    add('<rect x="%d" y="47" width="16" height="11" rx="2" fill="%s" stroke="%s" stroke-dasharray="3 2"/>'
        % (lx + 236, C_BLK, C_INS))
    add('<text x="%d" y="57" font-size="11" fill="%s">阻挡/失败窗口</text>' % (lx + 257, C_DIM))

    # 失败搜索窗口阴影带
    if blocked and blocked[1] > blocked[0]:
        bx1, bx2 = X(blocked[0]), X(blocked[1])
        bw = max(14.0, bx2 - bx1)
        add('<rect x="%.1f" y="%d" width="%.1f" height="96" rx="4" fill="%s" '
            'stroke="%s" stroke-width="1.2" stroke-dasharray="4 3" opacity="0.72"/>'
            % (bx1, Y_AXIS - 48, bw, C_BLK, C_INS))
        lbl = ("%s 搜索区无可用位点" % stage) if stage in ("2R", "3F", "5F/6R", "1F", "4R", "7F/8R") else "受阻区域"
        add('<text x="%.1f" y="%d" font-size="10.5" font-weight="700" fill="%s" text-anchor="middle" '
            'stroke="#FFFFFF" stroke-width="3" paint-order="stroke">%s</text>'
            % (bx1 + bw / 2.0, Y_AXIS - 56, C_INS, _e(lbl)))

    # 坐标轴 + 刻度
    add('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="%s" stroke-width="2.2"/>'
        % (X0 - 10, Y_AXIS, X1 + 10, Y_AXIS, C_AXIS))
    step = 500
    for s in (250, 500, 1000, 2000, 2500, 5000, 10000):
        if span / s <= 7:
            step = s
            break
    t = (lo // step + 1) * step
    while t < hi:
        x = X(t)
        add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="1" '
            'opacity=".55"/>' % (x, Y_AXIS - 6, x, Y_AXIS + 6, C_AXIS))
        t += step
    add('<text x="%d" y="%d" font-size="10.5" fill="%s">%s</text>'
        % (X0 - 10, Y_AXIS + 62, C_TICK, _pos(lo)))
    add('<text x="%d" y="%d" font-size="10.5" fill="%s" text-anchor="end">%s</text>'
        % (X1 + 10, Y_AXIS + 62, C_TICK, _pos(hi)))

    # 基因块（重叠基因错层高亮）
    _draw_genes(add, genes, lo, hi, X, y_axis=Y_AXIS, blocker_set=blocker_set)

    # 重叠区间括号标注
    if overlaps:
        o0 = overlaps[0]
        os_, oe_ = max(R["start"], o0["start"]), min(R["end"], o0["end"])
        if oe_ >= os_:
            ox1, ox2 = X(os_), X(oe_)
            mx = (ox1 + ox2) / 2.0
            add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="2"/>'
                % (ox1, Y_AXIS + 50, max(ox1 + 4, ox2), Y_AXIS + 50, C_INS))
            add('<text x="%.1f" y="%d" font-size="10.5" font-weight="700" fill="%s" text-anchor="middle" '
                'stroke="#FFFFFF" stroke-width="3" paint-order="stroke">与 %s 重叠 %d bp</text>'
                % (mx, Y_AXIS + 64, C_INS, _e(o0["gene"]), o0["ov_bp"]))

    # 最近空位箭头提示
    nf = fi.get("nearest_free")
    side = fi.get("side")
    if nf is not None and side in ("up", "dn"):
        plus = R["strand"] == "+"
        pos_nf = (R["start"] - nf) if ((side == "up" and plus) or (side == "dn" and not plus)) else (R["end"] + nf)
        x_nf = X(pos_nf)
        sgn = "−" if side == "up" else "+"
        add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="1.3" stroke-dasharray="3 2.5"/>'
            % (x_nf, Y_AXIS - 34, x_nf, Y_AXIS + 34, C_FWD))
        add('<circle cx="%.1f" cy="%d" r="3.5" fill="%s"/>' % (x_nf, Y_AXIS, C_FWD))
        anchor = "start" if x_nf < W_PX - 190 else "end"
        dx = 6 if anchor == "start" else -6
        add('<text x="%.1f" y="%d" font-size="10" font-weight="600" fill="%s" text-anchor="%s" '
            'stroke="#FFFFFF" stroke-width="3" paint-order="stroke">最近空位约 %s%s bp</text>'
            % (x_nf + dx, Y_AXIS - 36, C_FWD, anchor, sgn, _num(nf)))

    # 底部原因说明卡片（同莫兰迪风格）
    bx, by, bw, bh = X0, 240, X1 - X0, 88
    add('<rect x="%d" y="%d" width="%d" height="%d" rx="8" fill="#FCF6F6" stroke="#ECD4D4" stroke-width="1"/>'
        % (bx, by, bw, bh))
    add('<rect x="%d" y="%d" width="5" height="%d" rx="2.5" fill="%s"/>' % (bx, by, bh, C_INS))

    head_line = "卡点：%s" % (
        ("2R 上游 %d bp 内无可用位点" % fi.get("margin_limit", 1000)) if stage == "2R" else
        ("3F 下游 %d bp 内无可用位点" % fi.get("margin_limit", 1000)) if stage == "3F" else
        "内部检测引物 5F/6R 无法放置" if stage == "5F/6R" else
        ("%s 无可用候选" % stage if stage else "自动设计未通过"))
    add('<text x="%d" y="%d" font-size="12" font-weight="700" fill="%s">%s</text>'
        % (bx + 18, by + 22, C_INS, _e(head_line)))

    why = R.get("error", "")
    wlines = _wrap_text("原因：" + why, bw - 34, 11.0)[:2]
    for i, wl in enumerate(wlines):
        add('<text x="%d" y="%d" font-size="11" fill="%s">%s</text>'
            % (bx + 18, by + 44 + i * 16, C_TEXT, _e(wl)))

    diag = fi.get("diag") or ""
    if fi.get("lnc_blockers"):
        tip = "建议：阻挡基因含 lncRNA（%s），请到 wheatscab.com 核实后，在页面重新生成时勾选忽略该转录本。" % "、".join(fi["lnc_blockers"][:3])
    elif "GC" in diag:
        tip = "建议：该区段 GC 含量极端（常见于端粒/亚端粒 AT 富集区），可适度放宽 config.json 的 gc/tm 或改人工设计。"
    elif "Tm" in diag:
        tip = "建议：该区段 Tm 难以落入设定区间，可适度放宽 config.json 的 tm 或改人工设计。"
    elif "N 缺口" in diag or "染色体末端" in diag:
        tip = "建议：受染色体末端或组装缺口限制，无法自动设计，需人工核查或更换靶点。"
    elif overlaps:
        tip = "建议：目标基因与邻基因注释区间重叠，无法在不影响对方的情况下自动设计，请人工判断边界或更换靶点。"
    else:
        tip = "建议：放宽 margin 上限（config.json 中的 margin_tiers），或改用人工设计 / 更换靶点。"
    add('<text x="%d" y="%d" font-size="10.5" fill="%s">%s</text>'
        % (bx + 18, by + 78, C_DIM, _e(tip)))

    # 比例尺
    bar = 1000 if span > 6000 else (500 if span > 2600 else 250)
    bpx = bar / span * (X1 - X0)
    add('<line x1="%d" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="2.2"/>'
        % (X0, 344, X0 + bpx, 344, C_TICK))
    add('<text x="%.1f" y="%d" font-size="10" fill="%s" text-anchor="middle">%s</text>'
        % (X0 + bpx / 2, 338, C_TICK, _kb(bar)))
    add('<text x="%d" y="%d" font-size="10" fill="%s" text-anchor="end">'
        '虚线紫框 = lncRNA；浅灰虚线 = 已忽略转录本；红框 = 阻挡/重叠区</text>' % (X1, 344, C_TICK))
    add('</svg>')
    return "".join(o)


def build(R, width=W_PX):
    """返回完整的 <svg> 字符串；R 为 engine.design() 的结果（失败项自动转 build_failed）。"""
    if R.get("failed") or not R.get("primers"):
        return build_failed(R, width=width)
    genes = [g for g in (R.get("neighbors") or [])
             if g["end"] >= R["start"] - 5200 and g["start"] <= R["end"] + 5200]
    if not any(g.get("me") for g in genes):
        genes = [dict(gene=R["gene"], start=R["start"], end=R["end"],
                      strand=R["strand"], gap=0, me=True)]
    prim = R["primers"]

    xs, xe = [], []
    for g in genes:
        xs.append(g["start"])
        xe.append(g["end"])
    for c in prim.values():
        xs.append(c["g_start"])
        xe.append(c["g_end"])
    lo, hi = min(xs), max(xe)
    pad = max(170, int((hi - lo) * 0.035))
    lo = max(1, lo - pad)
    hi += pad
    span = float(hi - lo) or 1.0

    def X(v):
        return min(X1 + 30, max(X0 - 30, X0 + (v - lo) / span * (X1 - X0)))

    o = []
    add = o.append
    add('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" '
        'role="img" font-family="%s" xml:space="preserve">'
        '<rect width="%d" height="%d" fill="#FFFFFF"/>'
        % (W_PX, H_PX, width, int(H_PX * width / float(W_PX)), FONT, W_PX, H_PX))
    add('<title>%s 引物位置模式图</title>' % _e(R["gene"]))

    # ---- 标题：基因名加粗，其余小字用 | 分隔 ----
    add('<text x="%d" y="32" font-size="16.5" font-weight="700" fill="%s">%s</text>'
        % (X0, C_TEXT, _e(R["gene"])))
    nx = X0 + _tw(R["gene"], 16.5, True) + 12
    meta = " | ".join(["%s:%s–%s" % (_e(R["seqid"]), _num(R["start"]), _num(R["end"])),
                       ("负链 −" if R["strand"] == "-" else "正链 +"),
                       "基因 %s bp" % _num(R["gene_len"]), "窗口 ±5 kb"])
    add('<text x="%.1f" y="32" font-size="11" fill="%s">%s</text>' % (nx, C_DIM, meta))

    # ---- 图例（右对齐、比右边缘内收 60px）：正/反向都画成带箭头的直线 ----
    lx = X1 - 60 - 330
    add('<rect x="%d" y="45" width="16" height="11" rx="2" fill="%s"/>' % (lx, C_TGT))
    add('<text x="%d" y="55" font-size="11" fill="%s">目标基因</text>' % (lx + 21, C_DIM))
    add('<rect x="%d" y="45" width="16" height="11" rx="2" fill="%s"/>' % (lx + 82, C_NEI))
    add('<text x="%d" y="55" font-size="11" fill="%s">相邻基因</text>' % (lx + 103, C_DIM))
    add(_arrow(lx + 178, 51, 1, C_FWD, 17))
    add('<text x="%d" y="55" font-size="11" fill="%s">正向引物</text>' % (lx + 201, C_DIM))
    add(_arrow(lx + 281, 51, -1, C_REV, 17))
    add('<text x="%d" y="55" font-size="11" fill="%s">反向引物</text>' % (lx + 287, C_DIM))

    # ---- 坐标轴 + 刻度 ----
    add('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="%s" stroke-width="2.2"/>'
        % (X0 - 10, Y_AXIS, X1 + 10, Y_AXIS, C_AXIS))
    step = 500
    for s in (250, 500, 1000, 2000, 2500, 5000, 10000):
        if span / s <= 7:
            step = s
            break
    t = (lo // step + 1) * step
    while t < hi:
        x = X(t)
        add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="1" '
            'opacity=".55"/>' % (x, Y_AXIS - 6, x, Y_AXIS + 6, C_AXIS))
        t += step
    add('<text x="%d" y="%d" font-size="10.5" fill="%s">%s</text>'
        % (X0 - 10, Y_AXIS + 30, C_TICK, _pos(lo)))
    add('<text x="%d" y="%d" font-size="10.5" fill="%s" text-anchor="end">%s</text>'
        % (X1 + 10, Y_AXIS + 30, C_TICK, _pos(hi)))

    # ---- 基因块：放得进就写块内，重叠基因错层显示保留真实关系 ----
    _draw_genes(add, genes, lo, hi, X, y_axis=Y_AXIS)

    # ---- 基因间区：间隔 bp + 虚线引到轴上 ----
    gap_band = _Band(1)
    for i in range(len(genes) - 1):
        a, b = genes[i], genes[i + 1]
        gap = b["start"] - a["end"] - 1
        if gap <= 0:
            continue
        xa, xb = X(a["end"]), X(b["start"])
        if xb - xa < 52:
            continue
        gx = (xa + xb) / 2.0
        txt = ("间隔 " if xb - xa >= 120 else "") + _kb(gap)
        if gap_band.put(gx - 30, gx + 30, pad=6) != 0:
            continue
        add('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="1" '
            'stroke-dasharray="3.5 3.5"/>' % (gx, 181, gx, Y_AXIS + 5, C_DASH))
        add('<text x="%.1f" y="%d" font-size="10" text-anchor="middle" fill="%s" '
            'stroke="#FFFFFF" stroke-width="3" paint-order="stroke">%s</text>'
            % (gx, 192, C_TICK, txt))

    # ---- 引物：只有带箭头的直线，起点 = 5′ 端、尖端 = 延伸方向；与基因块留白 ----
    up, dn = _Band(2), _Band(2)
    plus = R["strand"] == "+"
    for k in ("1F", "2R", "3F", "4R", "5F", "6R", "7F", "8R"):
        c = prim[k]
        fwd = c["forward"]
        d = (1 if plus else -1) * (1 if fwd else -1)   # 正向随转录方向，反向相反
        x5 = X(c["g_start"] if (fwd == plus) else c["g_end"])
        ins = ((k == "2R" and R.get("margin_2R", 0) < 0) or
               (k == "3F" and R.get("margin_3F", 0) < 0))
        col = C_INS if ins else (C_FWD if fwd else C_REV)
        twid = _tw(k, 11.5, True)
        row = (up if fwd else dn).put(x5 - twid / 2 - 8, x5 + twid / 2 + 16)
        ay = (124 - row * 28) if fwd else (196 + row * 26)
        add('<g><title>%s  %s\n5′-%s-3′\n%s:%s–%s  Tm %.1f℃  GC %.1f%%</title>'
            % (_e(k), _e(R["gene"]), _e(c.get("seq_full", c["seq"])), _e(R["seqid"]),
               _num(c["g_start"]), _num(c["g_end"]), c["tm"], c["gc"]))
        add(_arrow(x5, ay, d, col))
        ly = ay - 12 if fwd else ay + 14
        add('<text x="%.1f" y="%d" font-size="11.5" font-weight="700" fill="%s" '
            'text-anchor="middle" stroke="#FFFFFF" stroke-width="3" paint-order="stroke">'
            '%s</text>' % (x5, ly, col, k))
        if ins:   # 伸入基因内部：实心圆点（带白边，缩略图也看得见）
            add('<circle cx="%.1f" cy="%d" r="4.2" fill="%s" stroke="#FFFFFF" '
                'stroke-width="1.6"/>' % (x5 + twid / 2 + 8, ly - 4, col))
        add('</g>')

    # ---- 比例尺 + 图注（同字号、同基线）----
    bar = 1000 if span > 6000 else (500 if span > 2600 else 250)
    bpx = bar / span * (X1 - X0)
    add('<line x1="%d" y1="%d" x2="%.1f" y2="%d" stroke="%s" stroke-width="2.2"/>'
        % (X0, 286, X0 + bpx, 286, C_TICK))
    add('<text x="%.1f" y="%d" font-size="10.5" fill="%s" text-anchor="middle">%s</text>'
        % (X0 + bpx / 2, 278, C_TICK, _kb(bar)))
    add('<text x="%d" y="%d" font-size="10.5" fill="%s" text-anchor="end">'
        '箭头 = 引物延伸方向；箭头长度仅为示意，起点 = 引物 5′ 端；● = 伸入基因内部</text>'
        % (X1, 286, C_TICK))
    add('</svg>')
    return "".join(o)
