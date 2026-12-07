"""Place panels from the original Illustrator master PDFs (figures/Figures/Figure{2,3,5}.pdf) into a matplotlib-built figure PDF as TRUE VECTOR objects
(live text, vector plots, embedded rasters at native resolution), with exact-colour patches for palette consistency.
Usage: records.append(dict(ax=ax, src="Figure2", clip=(x0,y0,x1,y1) in PDF points of the master page)); after fig.savefig(pdf): overlay(pdf, fig, records)."""
import re, fitz
R = "/Users/junbumkim/Documents/projects/active/ggo-imc/"
PATCH = {   # exact fill colours in the master streams -> shared-palette colours (r g b in 0-1)
    "Figure2": {rb"0\.243 0\.698 0\.459 rg": b"0.298 0.471 0.659 rg"},                      # normal tissue green -> normal blue (#4C78A8)
    "Figure3": {rb"0\.122 0\.467 0\.706 rg": None, rb"0\.329 0\.651 0\.455 rg": None, rb"1 0\.498 0\.055 rg": None},   # filled in below from plot_params
}
def _rgb(h): h = h.lstrip("#"); return " ".join(f"{int(h[i:i+2], 16) / 255:.3f}" for i in (0, 2, 4)).encode() + b" rg"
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
    return doc, n
def _fix_scalebars(pg, sdoc, rec, ox, oy, s):
    """IMC images are 1 px = 1 um. The master draws every 200 um bar at a fixed length although images sit at different pt/px, so replace each with a bar
    of 200 * (pt per native px) in the master's coordinates; old bar + label are covered in black (they sit in empty image corner)."""
    sp = sdoc[0]; cx0, cy0, cx1, cy1 = rec["clip"]; clip = fitz.Rect(*rec["clip"])
    T = lambda x, y: (ox + (x - cx0) * s, oy + (y - cy0) * s)
    for im in sp.get_image_info():
        r = fitz.Rect(im["bbox"])
        if im["width"] < 800 or not clip.contains(r) or r.is_empty or rec.get("skip_scalebar"): continue
        ppp = r.width / im["width"]; blen = 200 * ppp
        bars = [d["rect"] for d in sp.get_drawings() if d.get("fill") == (1.0, 1.0, 1.0) and d["rect"].height <= 6 and 12 <= d["rect"].width <= 60 and r.intersects(d["rect"]) and d["rect"].y0 > r.y0 + r.height * .6]
        txts = [fitz.Rect(sp_["bbox"]) for b in sp.get_text("dict", clip=r)["blocks"] for l in b.get("lines", []) for sp_ in l["spans"] if "200" in sp_["text"] and sp_["color"] == 0xFFFFFF]
        if not bars: continue
        bb = bars[0]
        for q in bars + txts:
            (a0, b0), (a1, b1) = T(q.x0 - .6, q.y0 - .6), T(q.x1 + .6, q.y1 + .6); pg.draw_rect(fitz.Rect(a0, b0, a1, b1), color=None, fill=(0, 0, 0), overlay=True)
        xr, yb = T(bb.x1, (bb.y0 + bb.y1) / 2); xl = xr - blen * s
        pg.draw_line((xl, yb), (xr, yb), color=(1, 1, 1), width=max(1.0, 3 * s) * .6, overlay=True)
        fs = 6.2 * s; lab = "200 \u00b5m"; tw = fitz.get_text_length(lab, fontname="helv", fontsize=fs); tx = min((xl + xr) / 2 - tw / 2, xr - tw)
        pg.insert_text((tx, yb - 2.0 * s), lab, fontsize=fs, color=(1, 1, 1), fontname="helv", overlay=True)
        print("scalebar: %.4f pt/px -> %.1f pt bar (master had %.1f)" % (ppp, blen, bb.width))
def overlay(pdf_path, fig, records, epi=None, out_png=None, dpi=250):
    docs = {}; tgt = fitz.open(pdf_path); pg = tgt[0]; W, H = pg.rect.width, pg.rect.height
    for rec in records:
        if rec["src"] not in docs: docs[rec["src"]] = patched(rec["src"], epi)[0]
        pos = rec["ax"].get_position(); x0, x1 = pos.x0 * W, pos.x1 * W; y0, y1 = (1 - pos.y1) * H, (1 - pos.y0) * H
        cx0, cy0, cx1, cy1 = rec["clip"]; s = min((x1 - x0) / (cx1 - cx0), (y1 - y0) / (cy1 - cy0)); w, h = (cx1 - cx0) * s, (cy1 - cy0) * s
        ox = x0 + (0 if rec.get("left") else ((x1 - x0) - w) / 2); oy = y0 + (0 if rec.get("top", True) else ((y1 - y0) - h) / 2)
        pg.show_pdf_page(fitz.Rect(ox, oy, ox + w, oy + h), docs[rec["src"]], 0, clip=fitz.Rect(*rec["clip"]), keep_proportion=True, overlay=True)
        for (mx0, my0, mx1, my1) in rec.get("mask", []):      # white cover over source-page marks (e.g. the master's own panel letter) inside the placed panel
            pg.draw_rect(fitz.Rect(ox + (mx0 - cx0) * s, oy + (my0 - cy0) * s, ox + (mx1 - cx0) * s, oy + (my1 - cy0) * s), color=None, fill=(1, 1, 1), overlay=True)
        _fix_scalebars(pg, docs[rec["src"]][0] if isinstance(docs[rec["src"]], tuple) else docs[rec["src"]], rec, ox, oy, s)
    tmp = pdf_path + ".tmp"; tgt.save(tmp, garbage=4, deflate=True); tgt.close(); import os; os.replace(tmp, pdf_path)
    if out_png: fitz.open(pdf_path)[0].get_pixmap(dpi=dpi).save(out_png)
