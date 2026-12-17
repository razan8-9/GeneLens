"""Render preview/app-preview.svg from real sample analysis.

Also renders preview/app-preview.png and .gif when Pillow is available.
The PNG/GIF are local-only (see .gitignore); the SVG is the one kept in
the repo. Run from the project root:  python3 tools/make_preview.py
"""

from __future__ import annotations

import html
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from genelens import base_composition, compare_sequences, find_orfs, find_sites  # noqa: E402
from genelens.primer import check_primer  # noqa: E402
from genelens.sample import SAMPLE_PRIMER, SAMPLE_SEQUENCE, SAMPLE_VARIANT  # noqa: E402

BG, CARD, INK, MUTED, ACCENT, ACCENT2 = "#0d1b1e", "#14303a", "#e8f2f0", "#9db8b2", "#2dd4a8", "#f5c86b"
W, H = 1200, 675


def analysis():
    comp = base_composition(SAMPLE_SEQUENCE)
    orf = find_orfs(SAMPLE_SEQUENCE, min_length_nt=30)[0]
    sites = find_sites(SAMPLE_SEQUENCE)
    primer = check_primer(SAMPLE_PRIMER)
    diff = compare_sequences(SAMPLE_SEQUENCE, SAMPLE_VARIANT)
    return comp, orf, sites, primer, diff


def track_x(pos: int, length: int, x0=70, x1=1130) -> float:
    return x0 + (x1 - x0) * (pos - 1) / max(length - 1, 1)


def make_svg() -> str:
    comp, orf, sites, primer, diff = analysis()
    n = len(SAMPLE_SEQUENCE)
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        f'<rect width="{W}" height="{H}" fill="{BG}"/>',
        f'<text x="70" y="78" font-family="sans-serif" font-size="46" font-weight="700" fill="{INK}">GeneLens</text>',
        f'<text x="70" y="112" font-family="sans-serif" font-size="21" fill="{MUTED}">'
        "DNA sequence analysis — app preview (built-in sample sequence)</text>",
        f'<rect x="70" y="140" width="1060" height="175" rx="16" fill="{CARD}"/>',
        f'<text x="100" y="182" font-family="sans-serif" font-size="20" fill="{MUTED}">'
        f"length {n} bp · GC {comp.gc_percent:.1f}% · "
        + "  ".join(f"{b} {comp.counts[b]}" for b in "ACGT") + "</text>",
    ]
    # GC bar
    parts.append(f'<rect x="100" y="200" width="1000" height="16" rx="8" fill="#0d1b1e"/>')
    parts.append(f'<rect x="100" y="200" width="{1000 * comp.gc_percent / 100:.0f}" height="16" rx="8" fill="{ACCENT}"/>')
    # Sequence track with ORF span and enzyme ticks
    y = 258
    parts.append(f'<line x1="70" y1="{y}" x2="1130" y2="{y}" stroke="{MUTED}" stroke-width="3"/>')
    ox0, ox1 = track_x(orf.start, n), track_x(orf.end, n)
    parts.append(f'<rect x="{ox0:.0f}" y="{y - 13}" width="{ox1 - ox0:.0f}" height="26" rx="6" fill="{ACCENT}" opacity="0.85"/>')
    parts.append(f'<text x="{ox0:.0f}" y="{y + 38}" font-family="sans-serif" font-size="17" fill="{ACCENT}">'
                 f"ORF {orf.start}–{orf.end} · {html.escape(orf.protein)}</text>")
    for site in sites:
        x = track_x(site.position, n)
        parts.append(f'<line x1="{x:.0f}" y1="{y - 22}" x2="{x:.0f}" y2="{y + 22}" stroke="{ACCENT2}" stroke-width="3"/>')
    parts.append(f'<text x="1130" y="{y + 38}" text-anchor="end" font-family="sans-serif" font-size="17" fill="{ACCENT2}">'
                 f"{len(sites)} restriction sites (10 enzymes)</text>")
    # Bottom cards
    cards = [
        ("Restriction digest", [f"{s.enzyme} @{s.position}" for s in sites[:4]]
         + [f"+ {len(sites) - 4} more sites"]),
        ("Primer check", [SAMPLE_PRIMER, f"Tm ≈ {primer.tm_recommended:.1f} °C ({primer.tm_method})",
                          f"GC {primer.gc_percent:.0f}% · {len(primer.warnings)} warnings"]),
        ("Compare two sequences", [f"identity {diff.identity_percent:.1f}%",
                                   "1 substitution, 1 insertion (2 bp)",
                                   "Needleman–Wunsch alignment"]),
    ]
    for idx, (title, lines) in enumerate(cards):
        x = 70 + idx * 365
        parts.append(f'<rect x="{x}" y="340" width="335" height="215" rx="16" fill="{CARD}"/>')
        parts.append(f'<text x="{x + 26}" y="386" font-family="sans-serif" font-size="22" font-weight="700" fill="{INK}">{title}</text>')
        for j, line in enumerate(lines):
            mono = ' font-family="monospace" font-size="16"' if j == 0 and idx == 1 else ' font-family="sans-serif" font-size="18"'
            parts.append(f'<text x="{x + 26}" y="{424 + j * 30}"{mono} fill="{MUTED}">{html.escape(line)}</text>')
    parts.append(f'<text x="70" y="625" font-family="sans-serif" font-size="18" fill="{MUTED}">'
                 "CLI: analyze · orf · digest · primer · compare    |    web demo in web/index.html</text>")
    parts.append(f'<text x="70" y="652" font-family="sans-serif" font-size="16" fill="{MUTED}">'
                 "Educational / research-learning tool — not for clinical or diagnostic use.</text>")
    parts.append("</svg>")
    return "\n".join(parts)


def make_png_gif() -> bool:
    try:
        from PIL import Image, ImageDraw, ImageFont
    except ImportError:
        print("Pillow not available; skipped PNG/GIF")
        return False
    comp, orf, sites, primer, diff = analysis()
    n = len(SAMPLE_SEQUENCE)

    def font(size, bold=False):
        names = ["DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"]
        for name in names:
            for base in ("/usr/share/fonts/truetype/dejavu/", ""):
                try:
                    return ImageFont.truetype(base + name, size)
                except OSError:
                    continue
        return ImageFont.load_default()

    def frame(scan_pos: int, cursor: bool = True):
        img = Image.new("RGB", (W, H), BG)
        d = ImageDraw.Draw(img)
        d.text((70, 40), "GeneLens", font=font(46, True), fill=INK)
        d.text((70, 100), "DNA sequence analysis — app preview (built-in sample)",
               font=font(21), fill=MUTED)
        d.rounded_rectangle([70, 140, 1130, 315], 16, fill=CARD)
        d.text((100, 158), f"length {n} bp · GC {comp.gc_percent:.1f}% · "
               + "  ".join(f"{b} {comp.counts[b]}" for b in "ACGT"),
               font=font(20), fill=MUTED)
        d.rounded_rectangle([100, 196, 1100, 212], 8, fill=BG)
        d.rounded_rectangle([100, 196, 100 + 1000 * comp.gc_percent / 100, 212], 8, fill=ACCENT)
        y = 258
        d.line([70, y, 1130, y], fill=MUTED, width=3)
        d.rounded_rectangle([track_x(orf.start, n), y - 13, track_x(orf.end, n), y + 13], 6, fill=ACCENT)
        for site in sites:
            x = track_x(site.position, n)
            d.line([x, y - 22, x, y + 22], fill=ACCENT2, width=3)
        d.text((track_x(orf.start, n), y + 20), f"ORF {orf.start}–{orf.end} · {orf.protein}",
               font=font(17), fill=ACCENT)
        # scanning cursor for the GIF
        if cursor:
            cx = track_x(scan_pos, n)
            d.line([cx, 150, cx, 310], fill="#ffffff", width=2)
        cards = [
            ("Restriction digest", [f"{s.enzyme} @{s.position}" for s in sites[:4]] + [f"+ {len(sites) - 4} more sites"]),
            ("Primer check", [SAMPLE_PRIMER, f"Tm ≈ {primer.tm_recommended:.1f} °C",
                              f"GC {primer.gc_percent:.0f}% · {len(primer.warnings)} warnings"]),
            ("Compare", [f"identity {diff.identity_percent:.1f}%",
                         "1 substitution, 1 insertion"]),
        ]
        for idx, (title, lines) in enumerate(cards):
            x = 70 + idx * 365
            d.rounded_rectangle([x, 340, x + 335, 555], 16, fill=CARD)
            d.text((x + 26, 362), title, font=font(22, True), fill=INK)
            for j, line in enumerate(lines):
                d.text((x + 26, 402 + j * 30), line, font=font(17), fill=MUTED)
        d.text((70, 600), "CLI: analyze · orf · digest · primer · compare   |   web demo in web/index.html",
               font=font(18), fill=MUTED)
        d.text((70, 632), "Educational / research-learning tool — not for clinical or diagnostic use.",
               font=font(16), fill=MUTED)
        return img

    out = ROOT / "preview"
    frame(n, cursor=False).save(out / "app-preview.png")
    frames = [frame(max(1, int(n * i / 17))) for i in range(18)]
    frames[0].save(out / "app-preview.gif", save_all=True, append_images=frames[1:],
                   duration=110, loop=0)
    return True


if __name__ == "__main__":
    preview = ROOT / "preview"
    preview.mkdir(exist_ok=True)
    (preview / "app-preview.svg").write_text(make_svg(), encoding="utf-8")
    print("wrote preview/app-preview.svg")
    if make_png_gif():
        print("wrote preview/app-preview.png and preview/app-preview.gif (local only)")
