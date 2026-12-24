# -*- coding: utf-8 -*-
"""双击启动 → 自动打开浏览器 → 输入基因号 → 出引物表。
不依赖 tkinter，Windows / macOS 通用。"""
import os, sys, traceback

_HERE0 = os.path.dirname(os.path.abspath(__file__))
_LOG = os.path.join(_HERE0, "启动日志.txt")
_LOG2 = os.path.join(_HERE0, "startup_log.txt")   # 纯 ASCII 镜像，供启动脚本 type 出来


def _trace(msg):
    """逐行追写启动日志并 fsync：即使随后发生原生崩溃（0xC0000005），也能看到卡在哪一步。"""
    for _p in (_LOG, _LOG2):
        try:
            with open(_p, "a", encoding="utf-8") as f:
                f.write(msg + "\n")
                f.flush()
                os.fsync(f.fileno())
        except Exception:
            pass


def _excepthook(t, v, tb):
    txt = "目录: %s\n\n%s" % (_HERE0, "".join(traceback.format_exception(t, v, tb)))
    _trace(txt)
    try:
        sys.stderr.write(txt)
    except Exception:
        pass
    print("\n启动失败：详细信息已写入本文件夹的「启动日志.txt」。")
    try:
        input("按回车键关闭本窗口…")
    except Exception:
        pass


try:
    # 两份日志都要清：boot._trace 两份都写，只清一份会让 ASCII 镜像无限追加
    for _lp in (_LOG, _LOG2):
        if os.path.exists(_lp):
            os.remove(_lp)
except Exception:
    pass

_trace("[1] 启动  %s  Python %s  %s" % (sys.platform, sys.version.split()[0], sys.executable))
sys.excepthook = _excepthook

# 让 Windows 便携版能找到 runtime 目录里的扩展模块（*.pyd 就放在那里）
for _p in (os.path.join(_HERE0, "libs"), _HERE0,
           os.path.dirname(os.path.abspath(sys.executable))):
    if _p and os.path.isdir(_p) and _p not in sys.path:
        sys.path.insert(0, _p)
_trace("[2] sys.path 就绪")

import json, threading, webbrowser, tempfile, io
_trace("[3] 标准库 OK")

from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlsplit
_trace("[4] http.server OK（socket/select 正常）")

HERE = _HERE0

import engine, designer, schematic, mut_primer
from boot import ENGINE
_trace("[5] engine/designer OK  ENGINE=%r" % (ENGINE,))

STATE = {"results": None, "mut_result": None, "cfg": None, "loaded": False}
LOCK = threading.Lock()
HTML_PAGE = open(os.path.join(HERE, "page.html"), encoding="utf-8").read()


def _load():
    if not STATE["loaded"]:
        cfg, genome, genes = engine.load_all(HERE)
        STATE["cfg"] = cfg
        STATE["genome"] = genome
        STATE["genes"] = genes
        STATE["loaded"] = True
        from boot import ENGINE
        STATE["engine"] = ENGINE


def check_lnc(gids, ignore_tx=None):
    _load()
    return engine.inspect_lnc(STATE["genes"], gids, ignore_tx=ignore_tx)


def do_design(gids, marker=None, ignore_tx=None):
    """返回 (items, meta, rows, marker)：items 是每个基因一张卡片的数据（顺序与输入一致），
    rows 是设计成功的原始结果（导出 Excel/CSV 用，不能拿 items 去导）。"""
    _load()
    cfg, genome, genes = STATE["cfg"], STATE["genome"], STATE["genes"]
    marker = (marker or "").strip()
    if marker not in (cfg.get("markers") or {}):
        raise ValueError("请先选择筛选标记盒（%s）" % " / ".join(cfg.get("markers") or {}))
    results, _miss = engine.design_many(genome, genes, cfg, gids, marker=marker, ignore_tx=ignore_tx)
    items, rows = [], []
    for R in results:
        poly = R.get("poly_info") or {}
        lnc = R.get("lnc_info") or {}
        has_lnc = bool(lnc.get("has_self") or lnc.get("has_adj"))
        if R.get("failed"):
            svg = ""
            if not R.get("miss") and R.get("seqid"):
                try:
                    svg = schematic.build_failed(R)
                except Exception:
                    svg = ""
                    _trace("[warn] 失败模式图出错 %s\n%s" % (R.get("gene"), traceback.format_exc()[-400:]))
            items.append(dict(
                gene=R.get("gene", "?"), failed=True, miss=bool(R.get("miss")),
                marker=R.get("marker", marker), text=designer.render(R), svg=svg, seqs=[],
                poly=bool(poly.get("has_poly")), has_lnc=has_lnc,
                lnc_info=lnc if has_lnc else None,
                ignored_tx=R.get("ignored_tx") or []))
            continue
        rows.append(R)
        try:
            svg = schematic.build(R)
        except Exception:
            svg = ""                                  # 图出错不能连累文字结果
            _trace("[warn] 模式图失败 %s\n%s" % (R["gene"], traceback.format_exc()[-400:]))
        items.append(dict(
            gene=R["gene"], failed=False, miss=False, marker=R.get("marker", ""),
            tag=designer._verdict(R)[0], text=designer.render(R), svg=svg,
            poly=bool(poly.get("has_poly")), has_lnc=has_lnc,
            lnc_info=lnc if has_lnc else None,
            ignored_tx=R.get("ignored_tx") or [],
            seqs=[R["primers"][k]["seq"] for k in
                  ("1F", "2R", "3F", "4R", "5F", "6R", "7F", "8R")]))
    return items, engine.meta(cfg), rows, marker


class H(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def log_error(self, fmt, *args):
        # 默认实现会调 log_message（已被静音），请求处理异常就再也看不到了
        _trace("[http] " + (fmt % args))

    def _send(self, code, body, ctype="application/json; charset=utf-8"):
        if isinstance(body, str):
            body = body.encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def _download(self, res, kind):
        """kind: 'xlsx' 或 'csv'。export_xlsx 在缺 openpyxl 时会改存 CSV 并返回真实路径，
        所以必须按返回值判断实际格式，否则会下载一个空文件。"""
        fd, tmp = tempfile.mkstemp(suffix="." + kind)
        os.close(fd)
        real = tmp
        try:
            if kind == "xlsx":
                real = designer.export_xlsx(res, tmp, cfg=STATE.get("cfg"))
            else:
                designer.export_csv(res, tmp)
            ext = os.path.splitext(real)[1].lower()
            with open(real, "rb") as fh:
                data = fh.read()
        finally:
            for p in {tmp, real}:
                try:
                    os.remove(p)
                except OSError:
                    pass
        ctype = ("application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
                 if ext == ".xlsx" else "text/csv; charset=utf-8")
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Disposition",
                         'attachment; filename="primers%s"' % ext)
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def _download_mut(self, res, kind):
        fd, tmp = tempfile.mkstemp(suffix="." + kind)
        os.close(fd)
        real = tmp
        try:
            if kind == "xlsx":
                real = mut_primer.export_mut_xlsx(res, tmp)
            else:
                mut_primer.export_mut_csv(res, tmp)
            ext = os.path.splitext(real)[1].lower()
            with open(real, "rb") as fh:
                data = fh.read()
        finally:
            for p in {tmp, real}:
                try:
                    os.remove(p)
                except OSError:
                    pass
        ctype = ("application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
                 if ext == ".xlsx" else "text/csv; charset=utf-8")
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Disposition",
                         'attachment; filename="mut_primers%s"' % ext)
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self):
        path = urlsplit(self.path).path
        if path == "/":
            self._send(200, HTML_PAGE, "text/html; charset=utf-8")
        elif path in ("/api/excel", "/api/csv"):
            with LOCK:
                res = STATE["results"]
            if not res:
                self._send(400, "还没有结果，请先生成引物。", "text/plain; charset=utf-8")
                return
            self._download(res, "xlsx" if path.endswith("excel") else "csv")
        elif path in ("/api/mut_excel", "/api/mut_csv"):
            with LOCK:
                res = STATE["mut_result"]
            if not res:
                self._send(400, "还没有点突变结果，请先设计。", "text/plain; charset=utf-8")
                return
            self._download_mut(res, "xlsx" if path.endswith("excel") else "csv")
        else:
            self._send(404, "not found", "text/plain")

    def do_POST(self):
        path = urlsplit(self.path).path
        try:
            n = int(self.headers.get("Content-Length", 0))
        except (TypeError, ValueError):
            n = 0
        try:
            req = json.loads(self.rfile.read(n) or b"{}")
        except Exception:
            req = {}
        if path == "/api/design":
            raw = req.get("gids", "")
            gids = [x.strip() for x in raw.replace(",", " ").replace("，", " ").replace("\n", " ").split() if x.strip()]
            if not gids:
                self._send(200, json.dumps({"ok": False, "msg": "请先输入基因号"}, ensure_ascii=False))
                return
            ignore_tx = req.get("ignore_tx") or ""
            prompt_lnc = bool(req.get("prompt_lnc", False))
            try:
                if prompt_lnc:
                    hits = check_lnc(gids, ignore_tx=ignore_tx)
                    if hits:
                        self._send(200, json.dumps({
                            "ok": True, "need_lnc_confirm": True,
                            "lnc_hits": hits, "url": engine.WHEATSCAB_URL
                        }, ensure_ascii=False))
                        return
                items, meta, rows, marker = do_design(gids, req.get("marker"), ignore_tx=ignore_tx)
            except ValueError as e:
                self._send(200, json.dumps({"ok": False, "msg": str(e)}, ensure_ascii=False))
                return
            except Exception:
                self._send(200, json.dumps({"ok": False, "msg": traceback.format_exc()[-800:]}, ensure_ascii=False))
                return
            with LOCK:
                STATE["results"] = rows or None
            ok = sum(1 for it in items if not it["failed"])
            self._send(200, json.dumps({"ok": True, "items": items, "meta": meta,
                                        "marker": marker, "n": len(items), "ok_n": ok},
                                       ensure_ascii=False))
        elif path == "/api/mutate":
            gid_raw = str(req.get("gid", "")).strip()
            muts_raw = str(req.get("muts", "")).strip()
            tx = str(req.get("tx", "")).strip() or None
            if not gid_raw:
                self._send(200, json.dumps({"ok": False, "msg": "请先输入基因号"}, ensure_ascii=False))
                return
            try:
                _load()
                cfg, genome, genes = STATE["cfg"], STATE["genome"], STATE["genes"]
                outer = None
                resolved = engine.resolve(gid_raw, genes)
                with LOCK:
                    prev = STATE["results"] or []
                for r in prev:
                    if not r.get("failed") and r.get("gene") == resolved:
                        outer = r.get("primers")
                        break
                res = mut_primer.design_mutations(genome, genes, cfg, gid_raw, muts_raw, tx=tx, outer_78=outer)
            except ValueError as e:
                self._send(200, json.dumps({"ok": False, "msg": str(e)}, ensure_ascii=False))
                return
            except Exception:
                self._send(200, json.dumps({"ok": False, "msg": traceback.format_exc()[-800:]}, ensure_ascii=False))
                return
            with LOCK:
                STATE["mut_result"] = res
            self._send(200, json.dumps({"ok": True, "result": res, "meta": engine.meta(cfg)}, ensure_ascii=False))
        elif path == "/api/mut_tx":
            gid_raw = str(req.get("gid", "")).strip()
            try:
                _load()
                g = engine.resolve(gid_raw, STATE["genes"])
                if not g:
                    self._send(200, json.dumps({"ok": False, "msg": "未找到基因"}, ensure_ascii=False))
                    return
                txs = mut_primer.list_cds_transcripts(STATE["genes"][g])
                self._send(200, json.dumps({"ok": True, "gene": g, "tx_list": txs}, ensure_ascii=False))
            except Exception as e:
                self._send(200, json.dumps({"ok": False, "msg": str(e)}, ensure_ascii=False))
        elif path == "/api/quit":
            # 只收 POST：任何本机网页用 <img src> 都触发不了退出
            self._send(200, json.dumps({"ok": True}), )
            threading.Timer(0.4, lambda: os._exit(0)).start()
        else:
            self._send(404, "not found", "text/plain")


def _open_browser(url):
    """Windows 下 os.startfile 比 webbrowser 可靠；失败再退回 webbrowser。"""
    if sys.platform.startswith("win"):
        try:
            os.startfile(url)
            return
        except Exception:
            pass
    try:
        webbrowser.open(url)
    except Exception:
        pass


def main():
    srv = ThreadingHTTPServer(("127.0.0.1", 0), H)
    port = srv.server_address[1]
    url = "http://127.0.0.1:%d/" % port
    try:
        with open(os.path.join(HERE, "网址.txt"), "w", encoding="utf-8") as f:
            f.write(url + "\n")
    except Exception:
        pass
    print("=" * 64)
    print("  敲除引物设计工具  已启动")
    print("")
    print("  浏览器页面：%s" % url)
    print("  如果浏览器没有自动打开，把上面这行网址复制到浏览器地址栏即可。")
    print("  （网址也写在本文件夹的「网址.txt」里）")
    print("")
    print("  用完请在页面点【退出】，或直接关掉这个黑窗口。")
    print("=" * 64)
    try:
        sys.stdout.flush()
    except Exception:
        pass
    if os.environ.get("PRIMER_TOOL_NO_BROWSER") != "1":
        threading.Timer(0.8, lambda: _open_browser(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
