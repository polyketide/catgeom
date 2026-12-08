"""Command-line interface for catgeom."""
from __future__ import annotations

import argparse
import json
import sys

from .evaluator import evaluate_complex, selftest
from .html_report import render_catgeom_html
from .reactive import near_attack_geometry


def _parse_pair(spec: str) -> tuple[str, str]:
    a, sep, b = spec.partition(",")
    if not sep or not a.strip() or not b.strip():
        raise argparse.ArgumentTypeError(f"expected 'A,B' pair, got {spec!r}")
    return a.strip(), b.strip()


def _parse_triple(spec: str) -> tuple[str, str, str]:
    parts = [p.strip() for p in spec.split(",")]
    if len(parts) != 3 or any(not p for p in parts):
        raise argparse.ArgumentTypeError(f"expected 'RESN,ATOM_A,ATOM_B', got {spec!r}")
    return parts[0], parts[1], parts[2]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="catgeom",
        description="Five-metric CPU evaluator for catalytic geometry in enzyme-ligand complexes.",
    )
    ap.add_argument("--selftest", action="store_true", help="Run positive/negative controls on the bundled HKAS PDB suite.")
    ap.add_argument("--struct-dir", help="Optional directory containing 8X3Z/8X3Y/8X3X/8XOD mmCIF files for --selftest.")
    ap.add_argument("--ref", help="Reference mmCIF (.cif or .cif.gz) file.")
    ap.add_argument("--pred", help="Predicted mmCIF (.cif or .cif.gz) file.")
    ap.add_argument("--lig", help="Three-letter (or chem-comp) ligand residue name.")
    ap.add_argument("--nac", type=_parse_pair, help="Donor,acceptor selectors as 'RES1:ATOM1,RES2:ATOM2'.")
    ap.add_argument("--covalent-intra", type=_parse_triple, help="Intra-ligand bond as 'RESN,ATOM_A,ATOM_B'.")
    ap.add_argument("--covalent-inter", type=_parse_pair, help="Inter-residue covalent pair as 'RES1,RES2'.")
    ap.add_argument("--attack", type=_parse_pair, help="Single-structure reactive geometry as 'NU_RES:ATOM,ELE_RES:ATOM' (uses --pred or --ref).")
    ap.add_argument("--carbonyl-o", help="Optional carbonyl oxygen selector 'RES:ATOM' for Burgi-Dunitz angle with --attack.")
    ap.add_argument("--include-water", action="store_true", help="Include crystallographic waters when scoring metal coordination.")
    ap.add_argument("--json", action="store_true", dest="as_json", help="Emit machine-readable JSON.")
    ap.add_argument("--html", help="Optional path to write a standalone interactive HTML dashboard.")
    args = ap.parse_args(argv)

    if args.selftest:
        return selftest(struct_dir=args.struct_dir)

    if args.attack and (args.pred or args.ref) and not (args.ref and args.pred and args.lig):
        target = args.pred or args.ref
        res = near_attack_geometry(target, args.attack[0], args.attack[1], carbonyl_o=args.carbonyl_o)
        print(json.dumps(res, indent=2))
        return 0 if res.get("ok") else 1

    if not (args.ref and args.pred and args.lig):
        ap.error("specify --selftest, or provide --ref, --pred, and --lig")

    report = evaluate_complex(
        args.ref,
        args.pred,
        args.lig,
        nac_pair=args.nac,
        covalent_intra=args.covalent_intra,
        covalent_inter=args.covalent_inter,
        exclude_water=not args.include_water,
    )
    if args.attack:
        report["reactive_attack"] = near_attack_geometry(args.pred, args.attack[0], args.attack[1], carbonyl_o=args.carbonyl_o, d_max=3.6)
    if args.html:
        from pathlib import Path as _P
        _P(args.html).write_text(render_catgeom_html([{"label_en": f"Ligand {args.lig}", "label_ja": f"リガンド {args.lig}", "report": report}], standalone=True), encoding="utf-8")
    if args.as_json:
        print(json.dumps(report, indent=2))
    else:
        print(f"Ligand: {report['ligand']}")
        print(f"  1. RMSD   : {report['rmsd']}")
        print(f"  2. Stereo : {report['stereo']}")
        print(f"  3. Metal  : {report['metal']}")
        if "covalent_intra" in report:
            print(f"  4. Cov(in): {report['covalent_intra']}")
        if "covalent_inter" in report:
            print(f"  4. Cov    : {report['covalent_inter']}")
        if "nac" in report:
            print(f"  5. NAC    : {report['nac']}")
            print(f"  5b. Sweep : spread={report['nac_sensitivity'].get('spread_A')} A, "
                  f"flip_at={report['nac_sensitivity'].get('flip_at_A')} A")
    return 0


if __name__ == "__main__":
    sys.exit(main())
