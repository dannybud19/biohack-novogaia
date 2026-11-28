"""How often do the synthetic failures occur on the real images? (not a pytest)

    uv run python tests/full_run_survey.py

Runs locally and prints counts, spectrum ids and words that recur on many images.
No m/z, intensity or full header text is printed or saved. Needs the JSON from
tests/full_run_diagnostics.py for the formula check.
"""
from __future__ import annotations

import os
import re
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from biohack import extract as ex
from full_run_diagnostics import ADDUCT_SHIFT, formula_mass, ids

RUN = Path("outputs/tester_full/run1")
INSTRUMENT_WORDS = {
    "orbitrap": r"orbitrap", "q exactive": r"q[ -]?exactive",
    "exploris/lumos/fusion/ltq": r"exploris|lumos|fusion|\bltq\b",
    "tof (any)": r"tof\b|t0f\b", "q-tof": r"q[ -]?t[o0]f",
    "qqq/triple quad": r"\bqqq\b|triple[ -]?quad", "trap": r"\btrap\b",
    "ftms/itms": r"\b(ft|it)ms\b", "hcd": r"\bhcd\b", "cid": r"\bcid\b",
    "maxis/impact/synapt/xevo": r"maxis|impact|synapt|xevo", "'instrument'": r"instrument",
}


def seen_but_not_read(text: str, header: dict) -> list[str]:
    """Signs that a field is printed but was not extracted (or was extracted wrongly)."""
    t, out = text, []
    if re.search(r"ES[l|1]\b", t):
        out.append("'ESI' read as ESl / ES| / ES1")
    if re.search(r"Product\s+[l1|]on", t):
        out.append("'Product Ion' read as 'Product lon'")
    if re.search(r"Product\s*[Il1|]on|\bMS2\b|MS/MS|\bms2\b|Precursor", t, re.I) \
            and "PEPMASS" not in header:
        out.append("precursor wording, no PEPMASS")
    if re.search(r"ESI|ES[+\-l|1]", t) and "IONMODE" not in header:
        out.append("ESI wording, no IONMODE")
    if re.search(r"[A-Za-z]-ESI", t):
        out.append("hyphenated x-ESI (read as negative mode)")
    if re.search(r"\beV\b|\d\s?eV|\bN?CE\b|\bCID\b|\bHCD\b|Collision", t) \
            and "COLLISION_ENERGY" not in header:
        out.append("energy wording, no COLLISION_ENERGY")
    if re.search(r"[\[{(]\s?\d?M\s?[+-]", t) and "ADDUCT" not in header:
        out.append("adduct wording, no ADDUCT")
    if re.search(r"\bC\d+H\d", t) and "FORMULA" not in header:
        out.append("formula wording, no FORMULA")
    if re.search(r"\bz\s?=\s?\d|charge", t, re.I):
        out.append("charge wording (CHARGE is never written)")
    return out


def colour_class(rgb: np.ndarray) -> str:
    r, g, b = (float(v) for v in rgb)
    top, low = max(r, g, b), min(r, g, b)
    if top < 90 and top - low < 40:
        return "black"
    if r > g + 40 and r > b + 40:
        return "red"
    if g > r + 40 and g > b + 20:
        return "green"
    if b > r + 15:
        saturation = (top - low) / max(top, 1)
        return "slate" if saturation < 0.45 and top > 90 else "blue/navy"
    return "grey" if top - low < 40 else "other"


def tick_like(bars, plot_h: int) -> bool:
    """Four or more short bars of the same height at even spacing."""
    short = [(x, h) for x, h in bars if h <= 0.04 * plot_h]
    for height in {h for _, h in short}:
        xs = np.sort([x for x, h in short if abs(h - height) <= 1])
        if len(xs) >= 4:
            gaps = np.diff(xs)
            step = Counter(np.round(gaps / 3)).most_common(1)[0][0] * 3
            if step > 20 and np.sum(np.abs(gaps - step) <= 3) >= 3:
                return True
    return False


def bars_on_ticks(bars, ink, p) -> int:
    """Short bars of near-equal height that stand exactly over a tick mark."""
    row = ink[min(ink.shape[0] - 1, p.base_bottom + 3), p.x0 + 4:p.x1 - 4]
    ticks = [p.x0 + 4 + (a + b) / 2 for a, b in ex.runs(row) if b - a <= 8]
    plot_h = p.base - p.y0
    on = [h for x, h in bars
          if h <= 0.04 * plot_h and any(abs(x - t) <= 2 for t in ticks)]
    return max((sum(abs(h - v) <= 1 for h in on) for v in on), default=0)


def survey(path: str) -> dict:
    rgb, ink, inverse = ex.straighten(ex.load_rgb(Path(path)))
    turned = bool(inverse[0, 1] != 0)
    min_px = ex.MIN_BAR_PX_TURNED if turned else ex.MIN_BAR_PX
    r, b = rgb[..., 0].astype(int), rgb[..., 2].astype(int)
    gray = rgb.astype(float) @ (0.299, 0.587, 0.114)
    with_slate = ink | ((b - r >= 20) & (gray < 200))
    wide = ink.copy()                           # join each column with its two neighbours
    wide[:, 1:] |= ink[:, :-1]
    wide[:, :-1] |= ink[:, 1:]
    panels = ex.find_panels(ink)
    stem, out = Path(path).stem, []
    for k, p in enumerate(panels):
        sid = stem if len(panels) == 1 else stem + "abcde"[min(k, 4)]
        bars = ex.find_bars(ink, p, min_px)
        if not bars:
            continue
        tallest = max(h for _, h in bars)
        plot_h = p.base - p.y0
        xs = np.array([x for x, _ in bars])
        broken, joined_max = 0, tallest
        for x, h in bars:
            if np.sum(np.abs(xs - x) <= 5) > 1:             # isolated bars only
                continue
            column = wide[p.y0:p.base, int(round(x))][::-1]
            joined = len(column) if column.all() else int(column.argmin())
            if joined >= 0.98 * len(column):                # that is the frame, not a bar
                continue
            joined_max = max(joined_max, joined)
            broken += joined >= 1.5 * h and joined >= h + 10
        slate_bars = ex.find_bars(with_slate, p, min_px)
        samples = Counter()
        for x, h in bars:
            if h >= 10:
                near = rgb[p.base - h // 2, max(0, int(x) - 1):int(x) + 2]
                samples[colour_class(near[near.sum(1).argmin()])] += 1
        top = 0 if k == 0 else panels[k - 1].base_bottom + 2
        text = ex.header_text(rgb, top, p.base)
        header = ex.read_header(text)
        below = ink[min(ink.shape[0] - 1, p.base_bottom + 3), p.x0 + 4:p.x1 - 4]
        out.append({
            "id": sid, "turned": turned,
            "colour": samples.most_common(1)[0][0] if samples else "unknown",
            "broken": int(broken),
            "rescaled": bool(joined_max > 1.05 * tallest),
            "slate_extra": len(slate_bars) - len(bars),
            "slate_tallest": bool(slate_bars
                                  and max(h for _, h in slate_bars) > min(1.05 * tallest, plot_h)),
            "tick_like": tick_like(bars, plot_h),
            "on_ticks": bars_on_ticks(bars, ink, p),
            "no_outward_ticks": not below.any(),
            "signs": seen_but_not_read(text, header),
            "instrument": [n for n, pat in INSTRUMENT_WORDS.items() if re.search(pat, text, re.I)],
            "words": {w.lower() for w in re.findall(r"[A-Za-z]{3,}", text)},
        })
    footer = ""
    if panels:
        footer = ex.header_text(rgb, panels[-1].base_bottom + 2, rgb.shape[0])
    return {"turned": turned, "panels": out, "id": stem,
            "footer_signs": seen_but_not_read(footer, {}),
            "footer_fields": sorted(ex.read_header(footer)),
            "footer_instrument": [n for n, pat in INSTRUMENT_WORDS.items()
                                  if re.search(pat, footer, re.I)]}


def formula_check() -> None:
    """Why do some FORMULA / PEPMASS pairs disagree?"""
    kinds: dict[str, list[str]] = {}
    for e in ex.load_all(RUN):
        for p in e.panels:
            if "FORMULA" not in p.header or "PEPMASS" not in p.header:
                continue
            m, pm = formula_mass(p.header["FORMULA"]), float(p.header["PEPMASS"])
            if m is None or any(abs(m + s - pm) <= 0.01 for s in ADDUCT_SHIFT):
                continue
            if any(abs(2 * m + s - pm) <= 0.02 for s in ADDUCT_SHIFT):
                kind = "dimer ion (both probably right)"
            elif any(abs((m + 2 * s) / 2 - pm) <= 0.02 for s in ADDUCT_SHIFT):
                kind = "doubly charged ion (both probably right)"
            elif any(abs(m + s - pm) <= 0.3 for s in ADDUCT_SHIFT):
                kind = "off by under 0.3 (a decimal digit or rare adduct)"
            else:
                kind = "off by more than 0.3 (one of the two is likely wrong)"
            kinds.setdefault(kind, []).append(p.spectrum_id)
    print("\n## FORMULA vs PEPMASS disagreements")
    for kind, hit in kinds.items():
        print(f"{kind}: {ids(hit)}")


def formula_zero_check() -> None:
    """A count that starts with 0 (e.g. N09) can only be a misread letter O."""
    hit = [p.spectrum_id for e in ex.load_all(RUN) for p in e.panels
           if re.search(r"[A-Za-z]0", p.header.get("FORMULA", ""))]
    print("FORMULA containing an element count that starts with 0:", ids(hit))


def main() -> None:
    files = sorted(str(f) for f in ex.IMAGES.iterdir()
                   if f.suffix.lower() in (".png", ".jpg", ".jpeg"))
    with ProcessPoolExecutor(max(1, (os.cpu_count() or 4) - 2)) as pool:
        results = list(pool.map(survey, files))
    panels = [p for r in results for p in r["panels"]]
    turned = [p for p in panels if p["turned"]]
    flat = [p for p in panels if not p["turned"]]
    print("images:", len(results), "straightened:", sum(r["turned"] for r in results))
    print("panels:", len(panels), "on straightened images:", len(turned))

    print("\n## bars cut short by a one-column wobble (isolated bars)")
    for label, group in (("straightened", turned), ("not straightened", flat)):
        hit = [p for p in group if p["broken"]]
        print(f"{label}: panels affected {len(hit)}/{len(group)}, "
              f"bars affected {sum(p['broken'] for p in hit)}")
        print(f"{label}: tallest bar would change (all intensities rescaled): "
              f"{ids(p['id'] for p in group if p['rescaled'])}")

    print("\n## bar colour (dominant per panel)")
    print(dict(Counter(p["colour"] for p in panels).most_common()))
    print("\n## bars gained if bluish-grey pixels count as ink")
    gain = [p for p in panels if p["slate_extra"] >= 2]
    print("panels gaining >=2 bars:", ids(p["id"] for p in gain))
    print("their dominant colours:", dict(Counter(p["colour"] for p in gain)))
    print("total bars gained:", sum(max(0, p["slate_extra"]) for p in panels))
    print("panels whose tallest bar grows >5%:", ids(p["id"] for p in panels if p["slate_tallest"]))

    print("\n## ticks read as bars")
    print("panels with no tick marks below the axis:",
          ids(p["id"] for p in panels if p["no_outward_ticks"]))
    print("panels with evenly spaced equal short bars:",
          ids(p["id"] for p in panels if p["tick_like"]))
    print("both:", ids(p["id"] for p in panels if p["tick_like"] and p["no_outward_ticks"]))
    print("panels with >=3 equal short bars standing on tick marks:",
          ids(p["id"] for p in panels if p["on_ticks"] >= 3))

    print("\n## text below the lowest x-axis (never read as header)")
    print("images with a header field there:",
          ids(r["id"] for r in results if r["footer_fields"]))
    print("fields:", dict(Counter(f for r in results for f in r["footer_fields"])))
    print("instrument wording:", dict(Counter(n for r in results for n in r["footer_instrument"])))

    print("\n## header text seen but not read")
    for sign in sorted({s for p in panels for s in p["signs"]}):
        print(f"{sign}: {ids((p['id'] for p in panels if sign in p['signs']), limit=12)}")
    print("\n## instrument wording in header text (panels)")
    found = Counter(n for p in panels for n in p["instrument"])
    for name in INSTRUMENT_WORDS:
        print(f"{name}: {found[name]}")
    words = Counter(w for p in panels for w in p["words"])
    print("\n## words on at least 40 panels (template wording)")
    print(", ".join(f"{w} {n}" for w, n in words.most_common() if n >= 40))
    formula_check()
    formula_zero_check()


if __name__ == "__main__":
    main()
