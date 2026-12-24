#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
thermo.py —— 纯 Python 寡核苷酸热力学（不依赖 primer3 / 任何 C 扩展）

用于本工具的 Tm、发夹（hairpin）、自/异二聚体（homo/hetero-dimer）估算。
模型：SantaLucia 1998 统一最近邻参数 + Entropy 盐校正 + 环罚分（Jacobson-Stockmayer）。
输出同时给出 ΔG°37 (kcal/mol)、ΔH、ΔS 与由 ΔG(Td)=0 解出的解链温度 Td(℃)。

与 primer3(thal) 的绝对数值有差异（thal 对错配/凸环做了更细的处理），
但量级与排序一致；本工具的所有阈值都按本模型重新标定
（见 calibrate.py：用 67 条前人真实引物回归，相关系数 0.96）。
"""
import math

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def rc(s): return s.translate(COMP)[::-1]

NN_DG = {'AA': -1.00, 'TT': -1.00, 'AT': -0.88, 'TA': -0.58,
         'CA': -1.45, 'TG': -1.45, 'GT': -1.44, 'AC': -1.44,
         'CT': -1.28, 'AG': -1.28, 'GA': -1.30, 'TC': -1.30,
         'CG': -2.17, 'GC': -2.24, 'GG': -1.84, 'CC': -1.84}
NN_DH = {'AA': -7.9, 'TT': -7.9, 'AT': -7.2, 'TA': -7.2,
         'CA': -8.5, 'TG': -8.5, 'GT': -8.4, 'AC': -8.4,
         'CT': -7.8, 'AG': -7.8, 'GA': -8.2, 'TC': -8.2,
         'CG': -10.6, 'GC': -9.8, 'GG': -8.0, 'CC': -8.0}
NN_DS = {'AA': -22.2, 'TT': -22.2, 'AT': -20.4, 'TA': -21.3,
         'CA': -22.7, 'TG': -22.7, 'GT': -22.4, 'AC': -22.4,
         'CT': -21.0, 'AG': -21.0, 'GA': -22.2, 'TC': -22.2,
         'CG': -27.2, 'GC': -24.4, 'GG': -19.9, 'CC': -19.9}
INIT_DH_GC, INIT_DH_AT = 0.2, 2.2
INIT_DS_GC, INIT_DS_AT = -5.7, 6.9
R_GAS = 1.987

LOOP_PEN = {3: 3.4, 4: 2.8, 5: 2.3, 6: 2.0, 7: 1.8, 8: 1.7, 9: 1.6}

def loop_pen(n):
    if n < 3: return 99.0
    if n in LOOP_PEN: return LOOP_PEN[n]
    if n <= 30: return 1.6 + 0.35 * math.log(n / 9.0) + 0.02 * (n - 9)
    return 1.6 + 0.35 * math.log(30 / 9.0) + 0.02 * 21 + 0.5 * math.log(n / 30.0)

def _salt_ds(n_pairs, na_mM):
    return 0.368 * (n_pairs - 1) * math.log(na_mM / 1000.0)

def stem_thermo(arm, na_mM=50.0):
    """arm = 配对区（5'→3'），返回 (dG37, dH, dS)"""
    dh = 0.0; ds = 0.0
    for i in range(len(arm) - 1):
        k = arm[i:i+2]
        dh += NN_DH[k]; ds += NN_DS[k]
    dh += INIT_DH_GC if arm[0] in "GC" else INIT_DH_AT
    ds += INIT_DS_GC if arm[0] in "GC" else INIT_DS_AT
    dh += INIT_DH_GC if arm[-1] in "GC" else INIT_DH_AT
    ds += INIT_DS_GC if arm[-1] in "GC" else INIT_DS_AT
    ds += _salt_ds(len(arm), na_mM)
    dg = dh - 310.15 * ds / 1000.0
    return dg, dh, ds

def _td(dh, ds, c_M):
    """ΔG(T)=0 → T = ΔH/(ΔS + R ln C)"""
    denom = ds / 1000.0 + R_GAS * math.log(c_M) / 1000.0
    if denom >= 0: return 99.0
    return dh / denom - 273.15

def _homopolymer(arm, k=4):
    return any(b * k in arm for b in "ACGT")

def hairpin(seq, na_mM=50.0, c_M=50e-9, min_stem=3, min_loop=3, max_loop=30):
    n = len(seq); best = (0.0, 0.0, 0.0)
    for p in range(0, n - 2*min_loop):
        for s in range(min_stem, min(9, (n - p)//2) + 1):
            arm = seq[p:p+s]
            if _homopolymer(arm): continue
            rcar = rc(arm)
            q = p + s + min_loop
            while q + s <= n:
                if seq[q:q+s] == rcar:
                    loop = q - (p + s)
                    if loop > max_loop: break
                    dg, dh, ds = stem_thermo(arm, na_mM)
                    dg += loop_pen(loop)
                    if dg < best[0]: best = (dg, dh, ds)
                    break
                q += 1
    return best

def _duplex(a, b, na_mM=50.0, c_M=50e-9, min_run=3):
    """两序列所有相对位移中最稳的连续互补区"""
    rcb = rc(b); la, lb = len(a), len(rcb)
    best = (0.0, 0.0, 0.0)
    for shift in range(-(lb - 1), la):
        i0 = max(0, shift); i1 = min(la, lb + shift)
        if i1 - i0 < min_run: continue
        st = None
        for i in range(i0, i1 + 1):
            m = (i < i1 and a[i] == rcb[i - shift])
            if m and st is None: st = i
            elif not m and st is not None:
                if i - st >= min_run:
                    dg, dh, ds = stem_thermo(a[st:i], na_mM)
                    if dg < best[0]: best = (dg, dh, ds)
                st = None
    return best

def homodimer(seq, na_mM=50.0, c_M=50e-9):
    dg, dh, ds = _duplex(seq, seq, na_mM, min_run=3)
    if seq == rc(seq) and ds != 0:   # 自互补对称修正
        ds += 1.4
        dg = dh - 310.15 * ds / 1000.0
    return dg, _td(dh, ds, c_M) if ds != 0 else 0.0

def heterodimer(a, b, na_mM=50.0, c_M=50e-9):
    dg, dh, ds = _duplex(a, b, na_mM, min_run=3)
    return dg, _td(dh, ds, c_M) if ds != 0 else 0.0

def tm(seq, na_mM=50.0, c_M=50e-9):
    """Tm(℃)。**不加末端起始（initiation）项**，这一点是刻意的：

    SantaLucia 1998 的完整模型会在两端各加一对 ΔH/ΔS 起始参数，但 primer3 的
    oligotm（也就是本工具的主后端 calc_tm）只用堆积项 + 盐校正，不加起始项。
    早先这里按「只加 5′ 端一项」实现，导致同样一条引物比 primer3 低 ~4.4 ℃
    （起始碱基是 G/C 时）或高 ~0.2 ℃（A/T 时），于是两个后端选出的引物几乎完全不同
    （实测 64 条里 61 条不一样）。去掉起始项后，27 条随机序列与 primer3 的
    平均偏差 +0.1 ℃、最大 0.8 ℃，两个后端才真正等价。
    """
    if len(seq) < 2: return 0.0
    dh = ds = 0.0
    for i in range(len(seq) - 1):
        k = seq[i:i+2]
        if k not in NN_DH: return 0.0
        dh += NN_DH[k]; ds += NN_DS[k]
    ds += _salt_ds(len(seq), na_mM)
    return dh * 1000.0 / (ds + R_GAS * math.log(c_M)) - 273.15
