"""Place panels from the original Illustrator master PDFs (figures/Figures/Figure{2,3,5}.pdf) into a matplotlib-built figure PDF as TRUE VECTOR objects
(live text, vector plots, embedded rasters at native resolution), with exact-colour patches for palette consistency.
Usage: records.append(dict(ax=ax, src="Figure2", clip=(x0,y0,x1,y1) in PDF points of the master page)); after fig.savefig(pdf): overlay(pdf, fig, records)."""
import pathlib as _pl; _ROOT = _pl.Path(__file__).resolve().parents[2].as_posix()  # repo root; no machine-specific paths
import re, fitz
R = (_ROOT + "/")
PATCH = {   # exact fill colours in the master streams -> shared-palette colours (r g b in 0-1)
    "Figure2": {rb"0\.243 0\.698 0\.459 rg": b"0.298 0.471 0.659 rg"},                      # normal tissue green -> normal blue (#4C78A8)
    "Figure3": {rb"0\.122 0\.467 0\.706 rg": None, rb"0\.329 0\.651 0\.455 rg": None, rb"1 0\.498 0\.055 rg": None},   # filled in below from plot_params
}
def _rgb(h): h = h.lstrip("#"); return " ".join(f"{int(h[i:i+2], 16) / 255:.3f}" for i in (0, 2, 4)).encode() + b" rg"

import os, numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
_B = os.path.expanduser("~/Library/CloudStorage/GoogleDrive-jkim0810@gmail.com/My Drive/01. WCM/GGO/Manuscipt-figures/subfigures/")
# Fig 3f zoom insets 2-4 in the Illustrator master are screenshots, vertically stretched ~5% (template-matched into the source TIFFs at r>=0.995: x scale 1.00 um/px,
# y scale 0.95). Replace each by the exact native crop (1 px = 1 um); canvas keeps the placed box aspect, remainder padded white. key = master image (w, h).
NATIVE_INSETS = {"Figure3": {
    (315, 153): (_B + "EMT FIGURES/EMT_GGO332T_1_LimeVimentin_MagentaCD163_YellowaSMA_RedPan_Cytokeratin.tiff", (813, 339, 312, 145)),
    (632, 632): (_B + "EMT FIGURES/EMT_GGO332T_1_LimeVimentin_MagentaCD163_YellowaSMA_RedPan_Cytokeratin.tiff", (164, 599, 632, 600)),
    (448, 448): (_B + "EMT FIGURES/EMT_Ki67_GGO385T_1_LimeVimentin_WhiteKi_67_RedPan_Cytokeratin.tiff", (76, 74, 448, 426))}}
def _native_insets(doc, name):
    spec = NATIVE_INSETS.get(name)
    if not spec: return
    sp = doc[0]; cache = {}
    for im in sp.get_image_info(xrefs=True):
        k = (im["width"], im["height"]); r = fitz.Rect(im["bbox"])
        if k not in spec or not im["xref"] or r.x0 < 460: continue
        tf, (x, y, w, h) = spec[k]
        if tf not in cache: cache[tf] = Image.open(tf).convert("RGB")
        H = max(h, int(round(w * r.height / r.width))); T_ = cache[tf]; y0 = min(y, T_.size[1] - H)   # extend the field of view with real neighbouring tissue instead of padding
        cv = T_.crop((x, y0, x + w, y0 + H)); out = f"/tmp/_inset_{name}_{k[0]}x{k[1]}.png"
        cv.save(out); sp.replace_image(im["xref"], filename=out); print("native inset", k, "->", (w, h), "canvas", (w, H))

# Fig 3f channel keys: the master prints one shared key (PanCK Vim aSMA CD3 CD20 CD163) on all three cores, but the source TIFFs show cores 2-3 lack the CD3/CD20 (and core 3 the
# CD163/aSMA) channels (no cyan; ~no magenta). Rewrite those keys from the source-file channel names. (master spans: line1 y~177.9/397.1, line2 y~184.7/404.0, x~341)
KEYFIX = {"Figure3": {
    "redact": [(341.0, 189.0, 395.0, 192.5), (340.5, 408.5, 395.0, 411.5), (380.0, 399.0, 392.0, 403.0)],     # core2 line2 (CD3 CD20 CD163); core3 line2; core3 aSMA
    "add": [("CD163", 341.6, 184.7, 0xFF00FF), ("Ki-67", 341.3, 404.0, 0xFFFFFF)]}}     # (text, x0, y0 of the master span box, colour)
def _keyfix_prep(doc, name):
    kf = KEYFIX.get(name)
    if not kf: return
    sp = doc[0]
    for q in kf["redact"]: sp.add_redact_annot(fitz.Rect(*q))
    sp.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE, graphics=fitz.PDF_REDACT_LINE_ART_NONE)
def _keyfix_draw(pg, rec, ox, oy, s):
    kf = KEYFIX.get(rec["src"]); cx0, cy0, cx1, cy1 = rec["clip"]
    for t, x, y, c in (kf or {}).get("add", []):
        if cx0 <= x <= cx1 and cy0 <= y <= cy1:
            pg.insert_text((ox + (x - cx0) * s, oy + (y + 6.6 - cy0) * s), t, fontsize=7.4 * s, color=tuple(((c >> k) & 255) / 255 for k in (16, 8, 0)), fontname="helv", overlay=True)
def patched(name, epi=None):
    doc = fitz.open(R + f"figures/Figures/{name}.pdf"); rules = dict(PATCH.get(name, {}))
    if name == "Figure3" and epi:
        rules = {rb"0\.122 0\.467 0\.706 rg": _rgb(epi["PanCK+"]), rb"0\.329 0\.651 0\.455 rg": _rgb(epi["RAGE+"]), rb"1 0\.498 0\.055 rg": _rgb(epi["PanCK+SFTPC+"])}
    n = 0
    for x in range(1, doc.xref_length()):
        try: st = doc.xref_stream(x)
        except Exception: continue
        if not st: continue
        new = st
        for pat, rep in rules.items(): new, k = re.subn(pat, rep, new); n += k
        if new != st: doc.update_stream(x, new)
    _native_insets(doc, name); _keyfix_prep(doc, name)
    return doc, n
def _prep_scalebars(doc):
    """Find every IMC scale bar (cores + insets: native 1 px = 1 um) in a source page, REMOVE the old bar and label from the source copy (redaction), and
    return [(image_rect, ppp, um, bar_rect)] so true bars (um * pt/px) can be drawn after placement."""
    sp = doc[0]; draws = sp.get_drawings(); out = []; red = []
    for im in sp.get_image_info():
        r = fitz.Rect(im["bbox"])
        if im["width"] < 300 or r.is_empty: continue
        bars = [d["rect"] for d in draws if d.get("fill") == (1.0, 1.0, 1.0) and d["rect"].height <= 6 and 12 <= d["rect"].width <= 60 and r.intersects(d["rect"]) and d["rect"].y0 > r.y0 + r.height * .55]
        spans = [(fitz.Rect(q["bbox"]), q["text"]) for b in sp.get_text("dict", clip=r)["blocks"] for l in b.get("lines", []) for q in l["spans"] if re.search(r"\d\s*[\u03bc\u00b5]m", q["text"])]
        if not bars or not spans: continue
        out.append((r, r.width / im["width"], float(re.search(r"(\d+)", spans[0][1]).group(1)), bars[0])); red += [bars[0]] + [x for x, _ in spans]
    for q in red: sp.add_redact_annot(q + (-.2, -.2, .2, .2))
    if red: sp.apply_redactions(images=fitz.PDF_REDACT_IMAGE_NONE, graphics=fitz.PDF_REDACT_LINE_ART_REMOVE_IF_COVERED)
    return out
def _fix_scalebars(pg, bars_info, rec, ox, oy, s):
    clip = fitz.Rect(*rec["clip"]); cx0, cy0 = rec["clip"][0], rec["clip"][1]; T = lambda x, y: (ox + (x - cx0) * s, oy + (y - cy0) * s)
    for r, ppp, um, bb in bars_info:
        if not clip.contains(r) or rec.get("skip_scalebar"): continue
        blen = um * ppp; xr, yb = T(bb.x1, (bb.y0 + bb.y1) / 2); xl = xr - blen * s
        pg.draw_line((xl, yb), (xr, yb), color=(1, 1, 1), width=max(1.0, 3 * s) * .6, overlay=True)
        fs = 6.2 * s; lab = "%d \u00b5m" % um; tw = 1.25 * fitz.get_text_length(lab, fontname="helv", fontsize=fs); tx = min((xl + xr) / 2 - tw / 2, xr - tw, T(r.x1, 0)[0] - tw - 1.5 * s)
        pg.insert_text((tx, yb - 2.0 * s), lab, fontsize=fs, color=(1, 1, 1), fontname="helv", overlay=True)
        print("scalebar %d um: %.4f pt/px -> %.1f pt bar (master had %.1f)" % (um, ppp, blen, bb.width))
def overlay(pdf_path, fig, records, epi=None, out_png=None, dpi=250):
    docs = {}; SB = {}; tgt = fitz.open(pdf_path); pg = tgt[0]; W, H = pg.rect.width, pg.rect.height
    for rec in records:
        if rec["src"] not in docs: docs[rec["src"]] = patched(rec["src"], epi)[0]; SB[rec["src"]] = _prep_scalebars(docs[rec["src"]])
        pos = rec["ax"].get_position(); x0, x1 = pos.x0 * W, pos.x1 * W; y0, y1 = (1 - pos.y1) * H, (1 - pos.y0) * H
        cx0, cy0, cx1, cy1 = rec["clip"]; s = min((x1 - x0) / (cx1 - cx0), (y1 - y0) / (cy1 - cy0)); w, h = (cx1 - cx0) * s, (cy1 - cy0) * s
        ox = x0 + (0 if rec.get("left") else ((x1 - x0) - w) / 2); oy = y0 + (0 if rec.get("top", True) else ((y1 - y0) - h) / 2)
        pg.show_pdf_page(fitz.Rect(ox, oy, ox + w, oy + h), docs[rec["src"]], 0, clip=fitz.Rect(*rec["clip"]), keep_proportion=True, overlay=True)
        for (mx0, my0, mx1, my1) in rec.get("mask", []):      # white cover over source-page marks (e.g. the master's own panel letter) inside the placed panel
            pg.draw_rect(fitz.Rect(ox + (mx0 - cx0) * s, oy + (my0 - cy0) * s, ox + (mx1 - cx0) * s, oy + (my1 - cy0) * s), color=None, fill=(1, 1, 1), overlay=True)
        _fix_scalebars(pg, SB[rec["src"]], rec, ox, oy, s); _keyfix_draw(pg, rec, ox, oy, s)
    tmp = pdf_path + ".tmp"; tgt.save(tmp, garbage=4, deflate=True); tgt.close(); import os; os.replace(tmp, pdf_path)
    if out_png: fitz.open(pdf_path)[0].get_pixmap(dpi=dpi).save(out_png)
