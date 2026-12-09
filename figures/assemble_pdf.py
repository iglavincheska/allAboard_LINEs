#!/usr/bin/env python3
"""Compose panel PDFs into one page, keeping vectors and embedded fonts.

Same row model as assemble_Figure5.py, but PDF in and PDF out. matplotlib
writes PDF with a subset of the font embedded (pdf.fonttype = 42), so the
text cannot be re-rendered in a substitute face -- which is the failure mode
SVG composition has. Nothing is rasterised and nothing is re-typeset.

Each panel keeps the size it was produced at. A row wider than the target is
scaled down as a whole, and the factor is reported.

Usage
-----
python3 /home/claude/scripts/assemble_pdf.py \
    --pdf-dir /Users/iglavinchesk/WP2/FINAL/figures/panels \
    --rows "e,f,g|L" \
    --width 183 \
    --out /Users/iglavinchesk/WP2/FINAL/figures/Figure5_MFS1.pdf
"""
import argparse
import os
import sys

from pypdf import PageObject, PdfReader, PdfWriter, Transformation

PT_PER_MM = 72.0 / 25.4


def page_size_mm(path):
    box = PdfReader(path).pages[0].mediabox
    return (float(box.width) / PT_PER_MM, float(box.height) / PT_PER_MM)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pdf-dir", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--rows", default="e,f,g|L")
    p.add_argument("--width", type=float, default=183.0,
                   help="page width in mm (Nature double column: 183)")
    p.add_argument("--gap", type=float, default=3.0)
    p.add_argument("--row-gap", type=float, default=3.0)
    p.add_argument("--margin", type=float, default=0.0)
    p.add_argument("--letters", default=None,
                   help="comma-separated, row-major; an empty entry leaves "
                        "that element unlettered. Default: none, so you can "
                        "letter both halves consistently when you merge.")
    p.add_argument("--letter-size", type=float, default=9.0)
    p.add_argument("--align", choices=["top", "centre"], default="centre")
    p.add_argument("--pattern", default="Figure5_panel_{}.pdf")
    a = p.parse_args()

    rows = [[k.strip() for k in r.split(",") if k.strip()]
            for r in a.rows.split("|")]
    rows = [r for r in rows if r]

    resolved, missing = [], []
    for r in rows:
        keep = []
        for k in r:
            f = os.path.join(a.pdf_dir, a.pattern.format(k))
            if os.path.exists(f):
                keep.append((k, f))
            else:
                missing.append(k)
        if keep:
            resolved.append(keep)
    if missing:
        print(f"  not found, skipped: {', '.join(missing)}")
    if not resolved:
        sys.exit(f"no panel PDFs in {a.pdf_dir} "
                 f"matching {a.pattern.format('<letter>')}")

    inner = a.width - 2 * a.margin
    placed, y = [], a.margin
    for r in resolved:
        sizes = [page_size_mm(f) for _, f in r]
        raw_w = sum(w for w, _ in sizes) + a.gap * (len(r) - 1)
        scale = min(1.0, inner / raw_w) if raw_w > 0 else 1.0
        if scale < 0.999:
            print(f"  row {'+'.join(k for k, _ in r)}: {raw_w:.1f} mm > "
                  f"{inner:.1f} mm, scaled to {scale:.3f}")
        row_h = max(h for _, h in sizes) * scale
        x = a.margin
        for (k, f), (w, h) in zip(r, sizes):
            dy = 0.0 if a.align == "top" else (row_h - h * scale) / 2
            placed.append({"key": k, "file": f, "x": x, "y_top": y + dy,
                           "scale": scale, "w": w * scale, "h": h * scale})
            x += w * scale + a.gap
        y += row_h + a.row_gap
    total_h = y - a.row_gap + a.margin

    page = PageObject.create_blank_page(
        width=a.width * PT_PER_MM, height=total_h * PT_PER_MM)
    for q in placed:
        src = PdfReader(q["file"]).pages[0]
        # PDF origin is bottom-left; the layout above measures from the top
        ty = (total_h - q["y_top"] - q["h"]) * PT_PER_MM
        page.merge_transformed_page(
            src, Transformation()
            .scale(q["scale"])
            .translate(q["x"] * PT_PER_MM, ty))

    if a.letters:
        letters = [s.strip() for s in a.letters.split(",")]
        if len(letters) < len(placed):
            sys.exit(f"--letters gives {len(letters)} labels "
                     f"for {len(placed)} panels")
        lab = _letter_layer(a.width, total_h, placed, letters, a.letter_size)
        if lab is not None:
            page.merge_page(lab)

    w = PdfWriter()
    w.add_page(page)
    with open(a.out, "wb") as fh:
        w.write(fh)

    print(f"wrote {a.out}  ({a.width:.0f} x {total_h:.1f} mm)")
    for q in placed:
        print(f"  {q['key']:<3} {os.path.basename(q['file']):<28} "
              f"{q['w']:6.1f} x {q['h']:5.1f} mm  at ({q['x']:.1f}, "
              f"{q['y_top']:.1f})")


def _letter_layer(width_mm, height_mm, placed, letters, size_pt):
    """Panel letters drawn with matplotlib, so the font is embedded like the
    panels' own text rather than relying on a base-14 PDF font."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        matplotlib.rcParams["pdf.fonttype"] = 42
        import matplotlib.pyplot as plt
    except ImportError:
        print("  matplotlib not available; no panel letters drawn")
        return None
    import io
    MM = 1 / 25.4
    fig = plt.figure(figsize=(width_mm * MM, height_mm * MM))
    for q, ch in zip(placed, letters):
        if not ch:
            continue
        fig.text(q["x"] / width_mm,
                 1 - (q["y_top"] + size_pt * 25.4 / 72.0) / height_mm,
                 ch, fontsize=size_pt, fontweight="bold", va="top", ha="left")
    buf = io.BytesIO()
    fig.savefig(buf, format="pdf", transparent=True)
    plt.close(fig)
    buf.seek(0)
    return PdfReader(buf).pages[0]


if __name__ == "__main__":
    main()