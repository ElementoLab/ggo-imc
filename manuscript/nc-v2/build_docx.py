#!/usr/bin/env python3
"""Rebuild submission docx files from the nc-v2 markdown working tree.

Usage: python3 manuscript/nc-v2/build_docx.py [--date YYYYMMDD]

Reads (never modifies): text/main.md, text/supplementary.md, baseline/02_ggo_figures_main.md,
baseline/03_ggo_table1.md. Images are taken from _media/. Writes to build/ (gitignored).
House style (word-docx skill): 1-inch margins, Arial, no text > 20 pt.
'[AUTHOR TO CONFIRM ...]' placeholders are highlighted yellow so they cannot be missed.
"""
import argparse, copy, datetime, os, re, subprocess, sys, tempfile
from docx import Document
from docx.enum.text import WD_COLOR_INDEX
from docx.oxml.ns import qn
from docx.shared import Inches, Pt

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
BUILD = os.path.join(HERE, "build")
JOBS = [  # (source md, output stem)
    ("text/main.md", "ggo_manuscript_nc-v2"),
    ("baseline/02_ggo_figures_main.md", "ggo_figures_main_nc-v2"),
    ("baseline/03_ggo_table1.md", "ggo_table1_nc-v2"),
    ("text/supplementary.md", "ggo_supplementary_nc-v2"),
    ("text/cover_letter_npo.md", "ggo_cover_letter_npo"),
]
IMG = re.compile(r'<img\s+src="([^"]+)"([^>]*?)/?>', re.S)
WIDTH = re.compile(r"width:\s*([\d.]+)in")
PLACEHOLDER = re.compile(r"\[AUTHOR TO CONFIRM[^\]]*\]")


def sup_sub(text):
    """pandoc 2.19 drops raw <sup>/<sub> in docx: convert to ^x^ / ~x~ (spaces escaped)."""
    f = lambda mark: (lambda m: mark + m.group(1).replace(" ", "\\ ") + mark)
    text = re.sub(r"<sup>(.*?)</sup>", f("^"), text, flags=re.S)
    return re.sub(r"<sub>(.*?)</sub>", f("~"), text, flags=re.S)


def md_images(text):
    """<img src=... style=width:Xin> (repo-relative) -> pandoc image with absolute path."""
    def sub(m):
        src = m.group(1)
        path = src if os.path.isabs(src) else os.path.join(REPO, src)
        w = WIDTH.search(m.group(2))
        w = min(float(w.group(1)), 6.5) if w else 6.0
        if not os.path.exists(path):
            sys.exit(f"missing image: {path}")
        return f"![]({path}){{width={w}in}}"
    return IMG.sub(sub, text)


def set_arial(rpr_parent):
    for rfonts in rpr_parent.iter(qn("w:rFonts")):
        for a in list(rfonts.attrib):
            del rfonts.attrib[a]
        for a in ("ascii", "hAnsi", "cs", "eastAsia"):
            rfonts.set(qn(f"w:{a}"), "Arial")


def ensure_rfonts(rpr):
    if rpr.find(qn("w:rFonts")) is None:
        rpr.insert(0, rpr.makeelement(qn("w:rFonts"), {}))


def postprocess(path):
    doc = Document(path)
    for s in doc.sections:
        s.left_margin = s.right_margin = s.top_margin = s.bottom_margin = Inches(1)
    # styles: Arial + cap sizes at 20 pt
    for st in doc.styles.element.iter(qn("w:style")):
        rpr = st.find(qn("w:rPr"))
        if rpr is not None:
            ensure_rfonts(rpr)
            for tag in ("w:sz", "w:szCs"):
                e = rpr.find(qn(tag))
                if e is not None and int(e.get(qn("w:val"))) > 40:
                    e.set(qn("w:val"), "40")
    dd = doc.styles.element.find(qn("w:docDefaults"))
    if dd is not None:
        rpr = dd.find(qn("w:rPrDefault")).find(qn("w:rPr"))
        ensure_rfonts(rpr)
    set_arial(doc.styles.element)
    # runs: Arial, cap size, highlight placeholders
    body = doc.element.body
    for p in body.iter(qn("w:p")):
        for r in list(p.iter(qn("w:r"))):
            rpr = r.find(qn("w:rPr"))
            if rpr is None:
                rpr = r.makeelement(qn("w:rPr"), {}); r.insert(0, rpr)
            ensure_rfonts(rpr)
            for tag in ("w:sz", "w:szCs"):
                e = rpr.find(qn(tag))
                if e is not None and int(e.get(qn("w:val"))) > 40:
                    e.set(qn("w:val"), "40")
    set_arial(body)
    n_hl = 0
    from docx.text.paragraph import Paragraph
    for p in list(body.iter(qn("w:p"))):
        para = Paragraph(p, doc)
        for run in list(para.runs):
            t = run.text
            if "AUTHOR TO CONFIRM" not in t:
                continue
            pieces, pos = [], 0
            for m in PLACEHOLDER.finditer(t):
                pieces += [(t[pos:m.start()], False), (m.group(0), True)]
                pos = m.end()
            pieces.append((t[pos:], False))
            anchor = run._r
            for txt, hl in pieces:
                if not txt:
                    continue
                new = copy.deepcopy(run._r)
                for tt in new.findall(qn("w:t")):
                    new.remove(tt)
                anchor.addnext(new)
                from docx.text.run import Run
                nr = Run(new, para); nr.text = txt
                if hl:
                    nr.font.highlight_color = WD_COLOR_INDEX.YELLOW; nr.bold = True; n_hl += 1
                anchor = new
            run._r.getparent().remove(run._r)
    doc.save(path)
    return n_hl


def override_fig5(raw):
    """Swap Fig. 5 image + legend for the v2 figure (deterministic k-means groups); other figures untouched.
    Legend text comes from figures/legends_main.md; image from figures/fig5_v2.png."""
    img = 'manuscript/nc-v2/figures/fig5_v2.png'
    i = raw.index("media/image5.png"); i = raw.rfind("<img", 0, i)
    j = raw.index("\n", raw.index("**Figure 5:", i))          # end of Figure 5 title line
    legends = open(os.path.join(HERE, "figures", "legends_main.md"), encoding="utf-8").read()
    k = legends.index("**Figure 5:"); body = legends[legends.index("\n\n", k):].strip()
    end = body.find("\n\n**Figure") if "\n\n**Figure" in body else len(body)
    block = f'<img src="{img}" style="width:4.9in;height:6.96in" />\n\n**Figure 5: Patient stratification based on the cellular architecture of LUAD lesions.**\n\n{body[:end]}\n'
    # drop the old legend paragraph (up to the next blank-line-separated block or EOF)
    rest = raw[j:]; m = rest.find("\n\n", 2); m2 = rest.find("\n\n", m + 2) if m != -1 else -1
    tail = rest[m2:] if m2 != -1 else ""
    return raw[:i] + block + tail


def override_fig(raw, n, img, w, h):
    """Swap Fig. n image (v2 patient-aware remake) and its legend (from figures/legends_main.md)."""
    i = raw.index(f"media/image{n}.png"); i = raw.rfind("<img", 0, i)
    t = raw.index(f"**Figure {n}:", i); j = raw.index("\n", t); title = raw[t:j].strip()
    legends = open(os.path.join(HERE, "figures", "legends_main.md"), encoding="utf-8").read()
    k = legends.index(f"**Figure {n}:"); k = legends.index("\n", k)
    e = min([x for x in (legends.find("\n\n<img", k), legends.find("\n\n**Figure", k)) if x != -1] or [len(legends)])
    body = legends[k:e].strip()
    rest = raw[j:]; m = rest.find("\n\n<img"); tail = rest[m:] if m != -1 else ""
    return raw[:i] + f'<img src="{img}" style="width:{w}in;height:{h}in" />\n\n{title}\n\n{body}\n' + tail


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--date", default=datetime.date.today().strftime("%Y%m%d"))
    date = ap.parse_args().date
    os.makedirs(BUILD, exist_ok=True)
    for src, stem in JOBS:
        raw = open(os.path.join(HERE, src), encoding="utf-8").read()
        if stem == "ggo_figures_main_nc-v2":
            raw = override_fig5(raw)
            raw = override_fig(raw, 2, 'manuscript/nc-v2/figures/fig2_v2.png', 6.5, 8.26)
            raw = override_fig(raw, 3, 'manuscript/nc-v2/figures/fig3_v2.png', 6.5, 6.68)
        text = sup_sub(md_images(raw))
        with tempfile.NamedTemporaryFile("w", suffix=".md", delete=False, dir=tempfile.gettempdir()) as f:
            f.write(text); tmp = f.name
        out = os.path.join(BUILD, f"{stem}_{date}.docx")
        subprocess.run(["pandoc", tmp, "-f", "markdown+raw_html+superscript", "-t", "docx", "-o", out,
                        f"--resource-path={REPO}"], check=True)
        os.unlink(tmp)
        n = postprocess(out)
        print(f"built {out}  (highlighted placeholders: {n})")


if __name__ == "__main__":
    main()
