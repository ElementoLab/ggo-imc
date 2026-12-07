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
    tmp = pdf_path + ".tmp"; tgt.save(tmp, garbage=4, deflate=True); tgt.close(); import os; os.replace(tmp, pdf_path)
    if out_png: fitz.open(pdf_path)[0].get_pixmap(dpi=dpi).save(out_png)
