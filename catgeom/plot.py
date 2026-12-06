"""Pure-stdlib SVG figure generator for catgeom NAC threshold sensitivity sweeps."""
from __future__ import annotations

from pathlib import Path
from typing import Any


def render_nac_sweep_svg(
    sensitivity: dict[str, Any],
    *,
    title: str = "Near-Attack Conformation (NAC) Threshold Sensitivity",
    subtitle: str = "",
) -> str:
    """Render a clean, standalone SVG chart of per-copy distances and threshold pass fraction."""
    if not sensitivity.get("ok"):
        raise ValueError(f"cannot plot failed sensitivity result: {sensitivity.get('note')}")

    sweep = sensitivity["sweep"]
    per_copy = sensitivity["per_copy"]
    flip = sensitivity.get("flip_at_A")
    w, h = 760, 340
    # Left panel: threshold sweep step plot (x: 68..435, y: 74..272)
    lx0, lx1, ly0, ly1 = 68.0, 435.0, 74.0, 272.0
    xs_vals = [r["d_max_A"] for r in sweep]
    xmin, xmax = min(xs_vals), max(xs_vals)

    def sx(val: float) -> float:
        return lx0 + (val - xmin) / max(1e-9, xmax - xmin) * (lx1 - lx0)

    def sy(frac: float) -> float:
        return ly1 - frac * (ly1 - ly0)

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
        f'font-family="Helvetica, Arial, sans-serif" font-size="12">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        f'<text x="24" y="28" font-size="15" font-weight="bold" fill="#1f2937">{title}</text>',
    ]
    if subtitle:
        parts.append(f'<text x="24" y="47" font-size="11.5" fill="#4b5563">{subtitle}</text>')

    # Grid & axes for left panel
    for frac, lbl in ((0.0, "0%"), (0.5, "50%"), (1.0, "100%")):
        yy = sy(frac)
        parts.append(f'<line x1="{lx0:.1f}" y1="{yy:.1f}" x2="{lx1:.1f}" y2="{yy:.1f}" stroke="#e5e7eb"/>')
        parts.append(f'<text x="{lx0 - 8:.1f}" y="{yy + 4:.1f}" text-anchor="end" fill="#6b7280">{lbl}</text>')
    for tick in (3.0, 3.5, 4.0, 4.5, 5.0):
        if xmin <= tick <= xmax:
            xx = sx(tick)
            parts.append(f'<line x1="{xx:.1f}" y1="{ly0:.1f}" x2="{xx:.1f}" y2="{ly1:.1f}" stroke="#f3f4f6"/>')
            parts.append(f'<text x="{xx:.1f}" y="{ly1 + 17:.1f}" text-anchor="middle" fill="#6b7280">{tick:.1f}</text>')

    # Highlight ambiguous partial zone if any
    partial_x = [r["d_max_A"] for r in sweep if r["verdict"] == "partial"]
    if partial_x:
        px0 = sx(min(partial_x) - 0.05)
        px1 = sx(max(partial_x) + 0.05)
        parts.append(f'<rect x="{px0:.1f}" y="{ly0:.1f}" width="{max(10.0, px1 - px0):.1f}" height="{ly1 - ly0:.1f}" fill="#fef3c7" opacity="0.85"/>')
        parts.append(f'<text x="{(px0 + px1) / 2:.1f}" y="{ly0 + 15:.1f}" text-anchor="middle" font-size="10.5" fill="#92400e">split verdict</text>')

    # Axes border
    parts.append(f'<line x1="{lx0:.1f}" y1="{ly1:.1f}" x2="{lx1:.1f}" y2="{ly1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    parts.append(f'<line x1="{lx0:.1f}" y1="{ly0:.1f}" x2="{lx0:.1f}" y2="{ly1:.1f}" stroke="#374151" stroke-width="1.2"/>')
    parts.append(f'<text x="{(lx0 + lx1) / 2:.1f}" y="{ly1 + 36:.1f}" text-anchor="middle" fill="#374151">NAC cutoff d_max (Å)</text>')
    parts.append(
        f'<text x="20" y="{(ly0 + ly1) / 2:.1f}" text-anchor="middle" fill="#374151" '
        f'transform="rotate(-90 20 {(ly0 + ly1) / 2:.1f})">Copies inside window</text>'
    )

    # Step polyline + dots
    pts = []
    for i, r in enumerate(sweep):
        xx = sx(r["d_max_A"])
        yy = sy(r["n_in"] / max(1, r["of"]))
        if i > 0:
            prev_y = sy(sweep[i - 1]["n_in"] / max(1, sweep[i - 1]["of"]))
            pts.append(f"{xx:.1f},{prev_y:.1f}")
        pts.append(f"{xx:.1f},{yy:.1f}")
    parts.append(f'<polyline fill="none" stroke="#0f766e" stroke-width="2.5" points="{" ".join(pts)}"/>')
    for r in sweep:
        xx = sx(r["d_max_A"])
        yy = sy(r["n_in"] / max(1, r["of"]))
        col = "#0f766e" if r["verdict"] == "all_in" else ("#d97706" if r["verdict"] == "partial" else "#dc2626")
        parts.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4" fill="{col}" stroke="#ffffff" stroke-width="1.2"/>')

    if flip is not None:
        fx = sx(flip)
        parts.append(f'<line x1="{fx:.1f}" y1="{ly0:.1f}" x2="{fx:.1f}" y2="{ly1:.1f}" stroke="#0f766e" stroke-dasharray="4,3"/>')
        parts.append(f'<text x="{fx + 6:.1f}" y="{ly0 + 30:.1f}" font-size="11" font-weight="bold" fill="#0f766e">all-in @ {flip:.1f} Å</text>')

    # Right panel: per-copy distance bars + blind DOF box (x: 472..736)
    rx0, rx1 = 475.0, 736.0
    parts.append(f'<text x="{rx0:.1f}" y="{ly0 + 2:.1f}" font-size="12.5" font-weight="bold" fill="#1f2937">Per-copy bond-forming distance</text>')
    bar_y = ly0 + 18.0
    for c in per_copy:
        frac = min(1.0, c["d_A"] / 5.0)
        bw = frac * 175.0
        parts.append(f'<text x="{rx0:.1f}" y="{bar_y + 13:.1f}" font-size="11.5" fill="#374151">Chain {c["chain"]}</text>')
        parts.append(f'<rect x="{rx0 + 56:.1f}" y="{bar_y:.1f}" width="{bw:.1f}" height="18" rx="3" fill="#0f766e" opacity="0.82"/>')
        parts.append(f'<text x="{rx0 + 62 + bw:.1f}" y="{bar_y + 13:.1f}" font-size="11.5" font-weight="bold" fill="#111827">{c["d_A"]:.2f} Å</text>')
        bar_y += 28.0

    # Blind DOF callout card
    box_y = max(bar_y + 14.0, 156.0)
    parts.append(f'<rect x="{rx0:.1f}" y="{box_y:.1f}" width="{rx1 - rx0:.1f}" height="{ly1 - box_y:.1f}" rx="6" fill="#f8fafc" stroke="#cbd5e1"/>')
    parts.append(f'<text x="{rx0 + 10:.1f}" y="{box_y + 19:.1f}" font-size="11.5" font-weight="bold" fill="#1f2937">Unconstrained (blind) DOFs:</text>')
    ty = box_y + 38.0
    for item in sensitivity.get("blind_to", [])[:4]:
        short = item if len(item) <= 38 else item[:36] + "..."
        parts.append(f'<text x="{rx0 + 12:.1f}" y="{ty:.1f}" font-size="10.5" fill="#475569">• {short}</text>')
        ty += 18.0

    parts.append(
        f'<text x="24" y="{h - 14}" font-size="10.5" fill="#6b7280">'
        f'Generated offline by catgeom · spread = {sensitivity["spread_A"]:.2f} Å '
        f'(min {sensitivity["d_min_A"]:.2f} Å, max {sensitivity["d_max_A"]:.2f} Å)</text>'
    )
    parts.append("</svg>\n")
    return "\n".join(parts)


def write_nac_sweep_svg(sensitivity: dict[str, Any], out_path: str | Path, **kwargs: Any) -> Path:
    p = Path(out_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(render_nac_sweep_svg(sensitivity, **kwargs), encoding="utf-8")
    return p
