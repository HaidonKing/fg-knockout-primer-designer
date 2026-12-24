#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
boot.py —— 零安装依赖引导

顺序：
  1) 直接 import primer3（用户自己装过 / dist 的 libs 里已带则用）
  2) pylibs/（开发机 pip --target 装的）
  3) wheels/ 里找与「当前平台 + Python 小版本」匹配的 wheel，解压到 .pylibs/ 后 import
  4) 都失败 → 退回纯 Python thermo 模型

安全措施：
  * primer3 是 C 扩展，某些 Windows 环境下 import 会原生崩溃（0xC0000005 访问冲突），
    Python 层抓不到。因此**先在子进程里试**，崩也只崩子进程，主程序照常起来。
  * primer3 的 __init__ 在扩展加载失败时仍会让 `import primer3` 成功但缺少函数，
    所以子进程与父进程都要做功能校验，不能只看 import 是否抛错。
"""
import os, sys, glob, zipfile, json, subprocess, platform as _pf

HERE = os.path.dirname(os.path.abspath(__file__))
WHL = os.path.join(HERE, "wheels")
LIB = os.path.join(HERE, ".pylibs")


def _trace(msg):
    """追写启动日志并 fsync —— 原生崩溃也能留下最后一步。"""
    for name in ("启动日志.txt", "startup_log.txt"):
        try:
            with open(os.path.join(HERE, name), "a", encoding="utf-8") as f:
                f.write(msg + "\n")
                f.flush()
                os.fsync(f.fileno())
        except Exception:
            pass


_PROBE = (
    "import sys,json\n"
    # Windows: 关掉「程序已停止工作」弹窗，别让探子的崩溃吓到用户
    "if sys.platform=='win32':\n"
    "    try:\n"
    "        import ctypes; ctypes.windll.kernel32.SetErrorMode(1|2)\n"
    "    except Exception: pass\n"
    "for p in json.loads(sys.argv[1]):\n"
    "    if p: sys.path.insert(0,p)\n"
    "import primer3\n"
    "miss=[n for n in ('calc_tm','calc_hairpin','calc_homodimer') if not hasattr(primer3,n)]\n"
    "print('MISSING:'+','.join(miss) if miss else round(float(primer3.calc_tm('ACGTGGTACGTACGT')),2))\n"
)


def _probe(paths):
    """在子进程里试加载 primer3；返回 (是否可用, 说明)。"""
    try:
        r = subprocess.run([sys.executable, "-c", _PROBE, json.dumps([p for p in paths])],
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
    except Exception as e:
        return False, "探针异常 %s" % e
    out = (r.stdout or b"").decode("utf-8", "replace").strip()
    err = (r.stderr or b"").decode("utf-8", "replace").strip()
    if r.returncode != 0:
        tail = err.splitlines()[-1] if err else ""
        return False, "子进程退出码 %s %s" % (r.returncode, tail)
    if not out:
        return False, "子进程无输出"
    if out.startswith("MISSING"):
        return False, "功能校验未过 %s" % out
    return True, "calc_tm=%s" % out


def _usable():
    try:
        import primer3
        assert hasattr(primer3, "calc_tm")
        assert hasattr(primer3, "calc_hairpin")
        assert hasattr(primer3, "calc_homodimer")
        assert primer3.calc_tm("ACGTACGTACGTACGTACGT") > 0
        return getattr(primer3, "__version__", "?")
    except Exception:
        return None


def _drop():
    for m in [k for k in sys.modules if k == "primer3" or k.startswith("primer3.")]:
        del sys.modules[m]


def _plat_tag():
    arch = _pf.machine().lower()
    if sys.platform.startswith("win"):
        return ["win_amd64"] if arch in ("amd64", "x86_64") else ["win32"]
    if sys.platform == "darwin":
        return ["macosx", "arm64"] if arch in ("arm64", "aarch64") else ["macosx", "x86_64"]
    return ["manylinux"] if arch in ("x86_64", "amd64") else ["linux"]


def ensure_primer3():
    ok, why = _probe(sys.path)
    _trace("[boot] 现有 sys.path 试 primer3：%s（%s）" % ("可用" if ok else "不可用", why))
    if ok:
        v = _usable()
        if v:
            return ("primer3", v)
        _trace("[boot] 子进程可用但父进程 import 失败，继续找其它来源")

    _drop()
    cp = "cp%d%d" % sys.version_info[:2]
    tags = _plat_tag()

    dev = os.path.join(HERE, "pylibs")
    if os.path.isdir(dev):
        ok, why = _probe([dev] + list(sys.path))
        _trace("[boot] pylibs/ 试 primer3：%s（%s）" % ("可用" if ok else "不可用", why))
        if ok:
            if dev not in sys.path:
                sys.path.insert(0, dev)
            _drop()
            v = _usable()
            if v:
                return ("pylibs", v)
            if dev in sys.path:
                sys.path.remove(dev)
        _drop()

    pats = ["*%s*%s*.whl" % (cp, tags[0])]
    if len(tags) == 2 and tags[0] == "macosx":
        pats = ["*%s*macosx*%s*.whl" % (cp, tags[1])]
    for pat in pats:
        for w in sorted(glob.glob(os.path.join(WHL, pat))):
            dst = os.path.join(LIB, os.path.basename(w)[:-4])
            if not os.path.isdir(dst):
                try:
                    os.makedirs(dst, exist_ok=True)
                    with zipfile.ZipFile(w) as z:
                        z.extractall(dst)
                except Exception:
                    continue
            ok, why = _probe([dst] + list(sys.path))
            _trace("[boot] wheel %s 试 primer3：%s（%s）" %
                   (os.path.basename(w), "可用" if ok else "不可用", why))
            if ok:
                if dst not in sys.path:
                    sys.path.insert(0, dst)
                _drop()
                v = _usable()
                if v:
                    return ("wheel", v)
                if dst in sys.path:
                    sys.path.remove(dst)
            _drop()

    _trace("[boot] primer3 全部不可用，退回纯 Python thermo 模型（结果仍然可用，二级结构为近似口径）")
    return ("pure", "thermo.py")


ENGINE = ensure_primer3()
_trace("[boot] ENGINE=%r" % (ENGINE,))
