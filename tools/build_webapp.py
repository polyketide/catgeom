#!/usr/bin/env python3
"""Build GitHub Pages interactive 6-Layer Catalytic Geometry Dashboard from committed HKAS benchmark JSONs."""
from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("html_report", REPO / "catgeom" / "html_report.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=Path("./site"))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    r1 = json.loads((REPO / "examples/demo/8X3X_eval_output.json").read_text(encoding="utf-8"))
    r2 = json.loads((REPO / "examples/demo/8XOD_eval_output.json").read_text(encoding="utf-8"))
    cases = [
        {"label_en": "PDB 8X3X · ENO + ThDP + Mg²⁺ (NAC Sweep)", "label_ja": "PDB 8X3X · ENO基質 + ThDP + Mg²⁺ (NAC感度)", "report": r1},
        {"label_en": "PDB 8XOD · A1LX0 Covalent Adduct (3D CIP R)", "label_ja": "PDB 8XOD · A1LX0共有結合付加体 (3D CIP R体)", "report": r2},
    ]
    (args.out / "index.html").write_text(mod.render_catgeom_html(cases, standalone=False), encoding="utf-8")
    print(f"Built catgeom interactive site at {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
