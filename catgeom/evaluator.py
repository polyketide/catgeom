"""Five-metric CPU evaluator for catalytic geometry in enzyme-ligand complexes.

Design principles:
  1. Binding is not catalysis: heavy-atom RMSD alone misses inverted stereochemistry,
     lost metal coordination, broken covalent intermediates, and non-productive attack geometry.
  2. Symmetry-aware, unaligned RMSD: uses RDKit ``CalcRMS`` (never ``GetBestRMS``, which
     superposes before scoring and measures conformer similarity rather than pose displacement).
  3. Compute stereochemistry from 3D coordinates: bond connectivity and CIP R/S labels are
     assigned directly from coordinates with hydrogens retained; unassignable centres stay ``?``.
  4. Report sensitivity and blind degrees of freedom: near-attack conformation (NAC) verdicts
     depend on the cutoff and vary across chains in the same crystal, so every NAC report pairs
     the distance with a per-copy threshold sweep and an explicit list of unconstrained coordinates.
  5. Flag rather than fabricate: missing ligands, atoms, or dependencies return ``ok: False``
     with an explicit reason instead of silent fallback scores.
"""
from __future__ import annotations

import gzip
import math
from pathlib import Path
from typing import Any

METALS = {"MG", "MN", "ZN", "FE", "CA", "NA", "K", "NI", "CO", "CU"}
WATERS = {"HOH", "WAT", "DOD"}
COORD_MAX = 2.8      # Upper cutoff (A) for first-shell metal-ligand coordination
COVALENT_MAX = 1.9   # Upper cutoff (A) for inter-residue covalent bond detection


# --------------------------------------------------------------------------- mmCIF I/O
def _read_text_maybe_gz(path: Path) -> str:
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            return fh.read()
    return path.read_text(encoding="utf-8", errors="replace")


def read_cif_atoms(path: str | Path) -> list[dict[str, Any]]:
    """Parse the ``_atom_site`` loop of an mmCIF (or ``.cif.gz``) file by header order."""
    p = Path(path)
    cols: list[str] = []
    atoms: list[dict[str, Any]] = []
    in_loop = False
    for line in _read_text_maybe_gz(p).splitlines():
        s = line.strip()
        if s.startswith("_atom_site."):
            cols.append(s.split(".", 1)[1])
            in_loop = True
            continue
        if in_loop and (s.startswith("ATOM") or s.startswith("HETATM")):
            parts: list[str] = []
            cur = ""
            quote: str | None = None
            for ch in s:
                if quote:
                    if ch == quote:
                        parts.append(cur)
                        cur, quote = "", None
                    else:
                        cur += ch
                elif ch in "\"'":
                    quote = ch
                elif ch.isspace():
                    if cur:
                        parts.append(cur)
                        cur = ""
                else:
                    cur += ch
            if cur:
                parts.append(cur)
            if len(parts) != len(cols):
                continue
            row = dict(zip(cols, parts))
            try:
                xyz = (float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"]))
            except (KeyError, ValueError):
                continue
            atoms.append({
                "group": row.get("group_PDB"),
                "elem": (row.get("type_symbol") or "").upper(),
                "name": row.get("label_atom_id") or "",
                "resn": (row.get("label_comp_id") or "").upper(),
                "chain": row.get("auth_asym_id") or row.get("label_asym_id") or "",
                "resi": row.get("auth_seq_id") or row.get("label_seq_id") or "",
                "alt": row.get("label_alt_id") or ".",
                "xyz": xyz,
            })
        elif in_loop and s.startswith(("#", "loop_", "_")) and atoms:
            break
    return atoms


def dist(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def angle_deg(
    a: tuple[float, float, float],
    b: tuple[float, float, float],
    c: tuple[float, float, float],
) -> float | None:
    v1 = [a[i] - b[i] for i in range(3)]
    v2 = [c[i] - b[i] for i in range(3)]
    n1 = math.sqrt(sum(x * x for x in v1))
    n2 = math.sqrt(sum(x * x for x in v2))
    if n1 == 0.0 or n2 == 0.0:
        return None
    cosv = max(-1.0, min(1.0, sum(v1[i] * v2[i] for i in range(3)) / (n1 * n2)))
    return math.degrees(math.acos(cosv))


def ligand_atoms(
    atoms: list[dict[str, Any]],
    resn: str,
    chain: str | None = None,
    resi: str | None = None,
    heavy_only: bool = True,
) -> list[dict[str, Any]]:
    target = resn.upper()
    return [
        a for a in atoms
        if a["resn"] == target
        and (a["elem"] != "H" or not heavy_only)
        and (chain is None or a["chain"] == chain)
        and (resi is None or a["resi"] == resi)
    ]


def ligand_copies(
    atoms: list[dict[str, Any]],
    resn: str,
    heavy_only: bool = True,
) -> list[tuple[tuple[str, str], list[dict[str, Any]]]]:
    """Group multiple copies of ``resn`` by ``(chain, resi)``."""
    target = resn.upper()
    keys = sorted({(a["chain"], a["resi"]) for a in atoms if a["resn"] == target})
    return [(k, ligand_atoms(atoms, target, k[0], k[1], heavy_only)) for k in keys]


# --------------------------------------------------------------------------- 1. RMSD
def metric_rmsd(ref_lig: list[dict[str, Any]], pred_lig: list[dict[str, Any]]) -> dict[str, Any]:
    """Symmetry-aware, unaligned ligand RMSD via RDKit ``CalcRMS``.

    Connectivity is inferred from 3D coordinates on both copies so symmetric functional
    groups (carboxylate, phenyl, phosphate) are matched without penalizing atom-label swaps.
    Falls back to atom-name pairing (explicitly flagged) only if RDKit cannot build both graphs.
    """
    if not ref_lig or not pred_lig:
        return {"ok": False, "note": "flag: empty ligand atom list"}
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import rdDetermineBonds, rdMolAlign

        RDLogger.DisableLog("rdApp.*")

        def _mol(lig: list[dict[str, Any]]):
            xyz = f"{len(lig)}\n\n" + "".join(
                f"{a['elem'].capitalize():2s} {a['xyz'][0]:10.4f} {a['xyz'][1]:10.4f} {a['xyz'][2]:10.4f}\n"
                for a in lig
            )
            m = Chem.MolFromXYZBlock(xyz)
            if m is not None:
                rdDetermineBonds.DetermineConnectivity(m)
            return m

        ma, mb = _mol(ref_lig), _mol(pred_lig)
        if ma is not None and mb is not None:
            v = rdMolAlign.CalcRMS(mb, ma)
            return {
                "ok": True,
                "rmsd_A": round(float(v), 3),
                "method": "RDKit CalcRMS (symmetry-aware, unaligned; connectivity from 3D)",
            }
    except Exception:  # noqa: BLE001
        pass

    ref_by = {a["name"]: a["xyz"] for a in ref_lig}
    pairs = [(ref_by[a["name"]], a["xyz"]) for a in pred_lig if a["name"] in ref_by]
    if not pairs:
        return {"ok": False, "note": "flag: no matching atom names and RDKit CalcRMS unavailable"}
    rms = math.sqrt(sum(dist(p, q) ** 2 for p, q in pairs) / len(pairs))
    return {
        "ok": True,
        "rmsd_A": round(rms, 3),
        "matched": len(pairs),
        "of": len(ref_lig),
        "method": "atom-name pairing (no symmetry correction)",
        "note": "flag: symmetric substituents may inflate RMSD without graph symmetry",
    }


# --------------------------------------------------------------------------- 2. Stereochemistry
def metric_stereo(lig: list[dict[str, Any]]) -> dict[str, Any]:
    """Compute CIP R/S stereocenters directly from 3D coordinates.

    Hydrogens must be retained whenever present in the structure; stripping hydrogens turns
    tertiary stereocenters into 3-coordinate carbons and silently hides chiral centers.
    """
    if not lig:
        return {"ok": False, "note": "flag: empty ligand atom list"}
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import rdDetermineBonds

        RDLogger.DisableLog("rdApp.*")
    except Exception:  # noqa: BLE001
        return {"ok": False, "note": "flag: RDKit is not installed"}

    xyz = f"{len(lig)}\n\n" + "".join(
        f"{a['elem'].capitalize():2s} {a['xyz'][0]:10.4f} {a['xyz'][1]:10.4f} {a['xyz'][2]:10.4f}\n"
        for a in lig
    )
    try:
        mol = Chem.MolFromXYZBlock(xyz)
        if mol is None:
            return {"ok": False, "note": "flag: could not build RDKit molecule from coordinates"}
        rdDetermineBonds.DetermineConnectivity(mol)
        Chem.AssignStereochemistryFrom3D(mol)
        centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "note": f"flag: stereochemistry assignment failed ({type(exc).__name__})"}
    return {
        "ok": True,
        "n_centres": len(centres),
        "n_hydrogens": sum(1 for a in lig if a["elem"] == "H"),
        "centres": [{"atom_idx": i, "label": str(lbl)} for i, lbl in centres],
        "note": "CIP assigned from 3D coordinates; '?' marks unassigned centers",
    }


# --------------------------------------------------------------------------- 3. Metal coordination
def metal_shells(
    atoms: list[dict[str, Any]],
    cutoff: float = COORD_MAX,
    exclude_water: bool = False,
) -> list[dict[str, Any]]:
    """Extract first-shell non-carbon, non-hydrogen coordinating atoms around each metal."""
    out: list[dict[str, Any]] = []
    for m in [a for a in atoms if a["resn"] in METALS and a["elem"] in METALS]:
        shell: list[dict[str, Any]] = []
        for a in atoms:
            if a is m or a["elem"] in ("C", "H") or a["resn"] in METALS:
                continue
            if exclude_water and a["resn"] in WATERS:
                continue
            d = dist(m["xyz"], a["xyz"])
            if d <= cutoff:
                shell.append({
                    "resn": a["resn"],
                    "resi": a["resi"],
                    "chain": a["chain"],
                    "atom": a["name"],
                    "elem": a["elem"],
                    "d_A": round(d, 2),
                })
        shell.sort(key=lambda s: s["d_A"])
        out.append({
            "metal": m["resn"],
            "chain": m["chain"],
            "resi": m["resi"],
            "n_coord": len(shell),
            "shell": shell,
            "ligand_set": sorted({f"{s['resn']}{s['resi']}:{s['atom']}" for s in shell}),
        })
    return out


def metric_metal(
    atoms: list[dict[str, Any]],
    cutoff: float = COORD_MAX,
    exclude_water: bool = False,
) -> dict[str, Any]:
    shells = metal_shells(atoms, cutoff=cutoff, exclude_water=exclude_water)
    return {
        "ok": True,
        "n_metals": len(shells),
        "exclude_water": exclude_water,
        "cutoff_A": cutoff,
        "metals": shells,
        "note": (
            f"non-carbon/non-hydrogen atoms within {cutoff} A excluding waters"
            if exclude_water
            else f"non-carbon/non-hydrogen atoms within {cutoff} A including waters"
        ),
    }


def compare_metal(
    ref_atoms: list[dict[str, Any]],
    pred_atoms: list[dict[str, Any]],
    cutoff: float = COORD_MAX,
    exclude_water: bool = True,
    match_within: float = 2.0,
) -> dict[str, Any]:
    """Match reference and predicted metals by position and score coordination-set Jaccard.

    Defaults to ``exclude_water=True`` because structure predictors rarely place explicit
    crystallographic waters; comparing with water included flags missing waters as lost ligands.
    """
    ref_shells = metal_shells(ref_atoms, cutoff, exclude_water)
    pred_shells = metal_shells(pred_atoms, cutoff, exclude_water)
    ref_pos = {
        id(x): next(
            a["xyz"] for a in ref_atoms
            if a["resn"] == x["metal"] and a["chain"] == x["chain"] and a["resi"] == x["resi"]
        )
        for x in ref_shells
    }
    pred_pos = {
        id(y): next(
            a["xyz"] for a in pred_atoms
            if a["resn"] == y["metal"] and a["chain"] == y["chain"] and a["resi"] == y["resi"]
        )
        for y in pred_shells
    }
    rows: list[dict[str, Any]] = []
    used: set[int] = set()
    for x in ref_shells:
        best = None
        for y in pred_shells:
            if id(y) in used:
                continue
            d = dist(ref_pos[id(x)], pred_pos[id(y)])
            if best is None or d < best[0]:
                best = (d, y)
        if best is None or best[0] > match_within:
            rows.append({
                "ref": f"{x['metal']}/{x['chain']}{x['resi']}",
                "matched": False,
                "note": f"flag: no predicted metal within {match_within} A",
            })
            continue
        d, y = best
        used.add(id(y))
        ref_set, pred_set = set(x["ligand_set"]), set(y["ligand_set"])
        common = ref_set & pred_set
        rows.append({
            "ref": f"{x['metal']}/{x['chain']}{x['resi']}",
            "matched": True,
            "metal_shift_A": round(d, 2),
            "n_coord_ref": x["n_coord"],
            "n_coord_pred": y["n_coord"],
            "shared_ligands": len(common),
            "jaccard": round(len(common) / max(1, len(ref_set | pred_set)), 2),
            "missing_in_pred": sorted(ref_set - pred_set)[:5],
            "extra_in_pred": sorted(pred_set - ref_set)[:5],
        })
    return {
        "ok": True,
        "exclude_water": exclude_water,
        "cutoff_A": cutoff,
        "n_ref": len(ref_shells),
        "n_pred": len(pred_shells),
        "rows": rows,
        "note": (
            "waters excluded (default) to avoid penalizing predictors that omit crystallographic waters"
            if exclude_water
            else "waters included; coordination count gaps may reflect missing solvent rather than ligand loss"
        ),
    }


# --------------------------------------------------------------------------- 4. Covalent bonds
def metric_covalent_intra(
    atoms: list[dict[str, Any]],
    resn: str,
    name_a: str,
    name_b: str,
    expect: tuple[float, float] = (1.3, 1.9),
) -> dict[str, Any]:
    """Check an intra-residue covalent bond (e.g., fused cofactor-substrate intermediates)."""
    out: list[dict[str, Any]] = []
    for (ch, ri), lig in ligand_copies(atoms, resn):
        by = {a["name"]: a for a in lig}
        if name_a not in by or name_b not in by:
            out.append({"chain": ch, "resi": ri, "ok": False, "note": f"flag: missing {name_a} or {name_b}"})
            continue
        d = dist(by[name_a]["xyz"], by[name_b]["xyz"])
        out.append({"chain": ch, "resi": ri, "ok": True, "d_A": round(d, 2), "bonded": expect[0] <= d <= expect[1]})
    good = [o for o in out if o.get("bonded")]
    return {
        "ok": True,
        "pair": f"{resn.upper()}:{name_a}-{name_b}",
        "n_copies": len(out),
        "n_bonded": len(good),
        "copies": out,
        "expect_A": list(expect),
        "note": "intra-ligand covalent bond check against expected distance window",
    }


def metric_covalent(
    atoms: list[dict[str, Any]],
    lig_resn: str,
    partner_resn: str,
    cutoff: float = COVALENT_MAX,
) -> dict[str, Any]:
    """Check for inter-residue covalent bond contacts between two residue names."""
    a_atoms = [a for a in atoms if a["resn"] == lig_resn.upper() and a["elem"] in ("C", "N", "O", "S")]
    b_atoms = [a for a in atoms if a["resn"] == partner_resn.upper() and a["elem"] in ("C", "N", "O", "S")]
    if not a_atoms or not b_atoms:
        return {"ok": False, "note": f"flag: residue {lig_resn} or {partner_resn} absent"}
    best = None
    hits: list[dict[str, Any]] = []
    for a in a_atoms:
        for b in b_atoms:
            d = dist(a["xyz"], b["xyz"])
            if best is None or d < best[0]:
                best = (d, a, b)
            if d <= cutoff:
                hits.append({
                    "a": f"{a['resn']}/{a['chain']}{a['resi']}:{a['name']}",
                    "b": f"{b['resn']}/{b['chain']}{b['resi']}:{b['name']}",
                    "d_A": round(d, 2),
                })
    assert best is not None
    d, a, b = best
    return {
        "ok": True,
        "covalent_found": bool(hits),
        "n_contacts": len(hits),
        "contacts": hits[:5],
        "closest_A": round(d, 2),
        "closest_pair": f"{a['resn']}:{a['name']} ... {b['resn']}:{b['name']}",
        "note": f"inter-residue distance <= {cutoff} A treated as covalent",
    }


# --------------------------------------------------------------------------- 5. NAC geometry & sensitivity
def metric_nac(
    atoms: list[dict[str, Any]],
    donor_sel: str,
    acceptor_sel: str,
    d_max: float = 4.0,
    angle_range: tuple[float, float] = (90.0, 130.0),
) -> dict[str, Any]:
    """Measure bond-forming donor...acceptor distance against an explicit NAC window."""
    def _find(sel: str) -> list[dict[str, Any]]:
        resn, _, name = sel.partition(":")
        return [a for a in atoms if a["resn"] == resn.upper() and a["name"] == name]

    a_atoms, b_atoms = _find(donor_sel), _find(acceptor_sel)
    if not a_atoms or not b_atoms:
        return {"ok": False, "note": f"flag: selector matched no atoms ({donor_sel} / {acceptor_sel})"}
    pairs = sorted(((dist(a["xyz"], b["xyz"]), a, b) for a in a_atoms for b in b_atoms), key=lambda t: t[0])
    d, a, b = pairs[0]
    return {
        "ok": True,
        "d_A": round(d, 2),
        "within_window": d <= d_max,
        "pair": f"{a['resn']}/{a['chain']}{a['resi']}:{a['name']} ... {b['resn']}/{b['chain']}{b['resi']}:{b['name']}",
        "window": {"d_max_A": d_max, "angle_deg": list(angle_range)},
        "note": "always pair with nac_sensitivity() to inspect per-copy spread and threshold dependence",
    }


def nac_sensitivity(
    atoms: list[dict[str, Any]],
    donor_sel: str,
    acceptor_sel: str,
    sweep: tuple[float, ...] = (3.0, 3.2, 3.4, 3.5, 3.6, 3.8, 4.0, 4.5, 5.0),
) -> dict[str, Any]:
    """Report per-copy NAC distances, threshold sweep, flip threshold, and blind DOFs."""
    def _find(sel: str) -> list[dict[str, Any]]:
        resn, _, name = sel.partition(":")
        return [a for a in atoms if a["resn"] == resn.upper() and a["name"] == name]

    a_atoms, b_atoms = _find(donor_sel), _find(acceptor_sel)
    if not a_atoms or not b_atoms:
        return {"ok": False, "note": f"flag: selector matched no atoms ({donor_sel} / {acceptor_sel})"}

    per_copy: list[dict[str, Any]] = []
    for a in a_atoms:
        cand = [(dist(a["xyz"], b["xyz"]), b) for b in b_atoms]
        if not cand:
            continue
        d, b = min(cand, key=lambda t: t[0])
        per_copy.append({
            "chain": a["chain"],
            "donor": f"{a['resn']}{a['resi']}:{a['name']}",
            "acceptor": f"{b['resn']}{b['resi']}:{b['name']}",
            "d_A": round(d, 2),
        })
    if not per_copy:
        return {"ok": False, "note": "flag: no donor-acceptor pairs found"}

    ds = [c["d_A"] for c in per_copy]
    table: list[dict[str, Any]] = []
    flip: float | None = None
    for thr in sweep:
        n_in = sum(1 for d in ds if d <= thr)
        verdict = "all_in" if n_in == len(ds) else ("partial" if n_in else "all_out")
        table.append({"d_max_A": thr, "n_in": n_in, "of": len(ds), "verdict": verdict})
        if flip is None and n_in == len(ds):
            flip = thr
    return {
        "ok": True,
        "per_copy": per_copy,
        "d_min_A": min(ds),
        "d_max_A": max(ds),
        "spread_A": round(max(ds) - min(ds), 2),
        "sweep": table,
        "flip_at_A": flip,
        "constrains": ["bond-forming interatomic distance (1 DOF)"],
        "blind_to": [
            "attack trajectory angle (donor-electrophile-leaving group)",
            "prochiral face / substituent stereochemical orientation",
            "cofactor ring conformation and torsion",
            "active-site water and hydrogen-bond network",
        ],
        "rule": (
            "This window constrains only one distance DOF; do not use it alone to rank "
            "substrates that differ along unconstrained coordinates."
        ),
    }


# --------------------------------------------------------------------------- Perturbation & high-level API
def perturb(lig: list[dict[str, Any]], shift: float = 2.0, axis: int = 0) -> list[dict[str, Any]]:
    """Negative control: translate a ligand rigidly by ``shift`` A along ``axis``."""
    out = []
    for a in lig:
        xyz = list(a["xyz"])
        xyz[axis] += shift
        out.append({**a, "xyz": (xyz[0], xyz[1], xyz[2])})
    return out


def mirror(lig: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Negative control: reflect x -> -x to invert every stereocenter."""
    return [{**a, "xyz": (-a["xyz"][0], a["xyz"][1], a["xyz"][2])} for a in lig]


def evaluate_complex(
    ref_path: str | Path,
    pred_path: str | Path,
    lig_resn: str,
    *,
    nac_pair: tuple[str, str] | None = None,
    covalent_intra: tuple[str, str, str] | None = None,
    covalent_inter: tuple[str, str] | None = None,
    exclude_water: bool = True,
) -> dict[str, Any]:
    """Run all requested catalytic-geometry metrics comparing ``pred_path`` against ``ref_path``."""
    ref_atoms = read_cif_atoms(ref_path)
    pred_atoms = read_cif_atoms(pred_path)
    ref_copies = ligand_copies(ref_atoms, lig_resn, heavy_only=True)
    pred_copies = ligand_copies(pred_atoms, lig_resn, heavy_only=True)
    pred_copies_h = ligand_copies(pred_atoms, lig_resn, heavy_only=False)

    res: dict[str, Any] = {
        "ref": str(ref_path),
        "pred": str(pred_path),
        "ligand": lig_resn.upper(),
        "rmsd": (
            metric_rmsd(ref_copies[0][1], pred_copies[0][1])
            if (ref_copies and pred_copies)
            else {"ok": False, "note": f"flag: ligand {lig_resn.upper()} missing in reference or prediction"}
        ),
        "stereo": (
            metric_stereo(pred_copies_h[0][1])
            if pred_copies_h
            else {"ok": False, "note": f"flag: ligand {lig_resn.upper()} missing in prediction"}
        ),
        "metal": compare_metal(ref_atoms, pred_atoms, exclude_water=exclude_water),
    }
    if covalent_intra:
        res["covalent_intra"] = metric_covalent_intra(pred_atoms, *covalent_intra)
    if covalent_inter:
        res["covalent_inter"] = metric_covalent(pred_atoms, *covalent_inter)
    if nac_pair:
        res["nac"] = metric_nac(pred_atoms, *nac_pair)
        res["nac_sensitivity"] = nac_sensitivity(pred_atoms, *nac_pair)
    return res


# --------------------------------------------------------------------------- Built-in HKAS self-test
HKAS_CASES: dict[str, dict[str, Any]] = {
    "8X3Z": {"name": "CsmA-ThDP", "lig": "TPP", "layer": "cofactor + metal"},
    "8X3Y": {"name": "BbmA-ThDP", "lig": "TPP", "layer": "cofactor + metal"},
    "8X3X": {
        "name": "BbmA-ThDP-HPPA",
        "lig": "ENO",
        "layer": "cofactor + metal + substrate",
        "nac": ("TPP:C2", "ENO:C2"),
    },
    "8XOD": {
        "name": "BbmA G484F-ThDP-CBOA covalent adduct",
        "lig": "A1LX0",
        "layer": "cofactor + metal + covalent intermediate",
        "covalent_intra": ("A1LX0", "C2", "C8"),
    },
}


def _find_example_dir() -> Path | None:
    here = Path(__file__).resolve().parent
    for cand in (here.parent / "examples" / "hkas", Path.cwd() / "examples" / "hkas"):
        if cand.is_dir():
            return cand
    return None


def _resolve_cif(struct_dir: Path, pdb_id: str) -> Path | None:
    for ext in (".cif.gz", ".cif"):
        p = struct_dir / f"{pdb_id}{ext}"
        if p.is_file():
            return p
    return None


def selftest(struct_dir: str | Path | None = None, quiet: bool = False) -> int:
    """Run positive and negative controls across the four public HKAS PDB structures."""
    sdir = Path(struct_dir) if struct_dir else _find_example_dir()
    if sdir is None or not sdir.is_dir():
        if not quiet:
            print("FAIL: examples/hkas structure directory not found")
        return 1

    ok_all = True
    log = (lambda *_: None) if quiet else print
    log("== catgeom selftest (HKAS public PDB suite: 8X3Z, 8X3Y, 8X3X, 8XOD) ==")

    for pdb_id, meta in HKAS_CASES.items():
        path = _resolve_cif(sdir, pdb_id)
        if path is None:
            log(f"  FAIL  {pdb_id}: missing CIF in {sdir}")
            ok_all = False
            continue
        atoms = read_cif_atoms(path)
        copies = ligand_copies(atoms, meta["lig"], heavy_only=True)
        copies_h = ligand_copies(atoms, meta["lig"], heavy_only=False)
        if not copies:
            log(f"  FAIL  {pdb_id}: ligand {meta['lig']} not found")
            ok_all = False
            continue

        (ch, ri), lig = copies[0]
        r_pos = metric_rmsd(lig, lig)
        r_neg = metric_rmsd(lig, perturb(lig, 2.0))
        pos_ok = bool(r_pos.get("ok") and r_pos["rmsd_A"] < 0.01)
        neg_ok = bool(r_neg.get("ok") and r_neg["rmsd_A"] > 1.5)
        ok_all &= pos_ok and neg_ok

        lig_h = copies_h[0][1] if copies_h else lig
        st = metric_stereo(lig_h)
        st_mir = metric_stereo(mirror(lig_h))
        labels = [c["label"] for c in st.get("centres", [])]
        labels_m = [c["label"] for c in st_mir.get("centres", [])]
        if pdb_id == "8XOD":
            stereo_ok = bool(st.get("ok") and labels == ["R"] and labels_m == ["S"])
            ok_all &= stereo_ok
        else:
            stereo_ok = bool(st.get("ok"))
            ok_all &= stereo_ok

        shifted = [
            ({**a, "xyz": (a["xyz"][0] + 1.5, a["xyz"][1], a["xyz"][2])}
             if (a["resn"] in METALS and a["elem"] in METALS) else a)
            for a in atoms
        ]
        metal_ok = True
        for excl in (True, False):
            cp = compare_metal(atoms, atoms, exclude_water=excl)
            cn = compare_metal(atoms, shifted, exclude_water=excl)
            metal_ok &= bool(cp["rows"]) and all(r.get("matched") and r.get("jaccard") == 1.0 for r in cp["rows"])
            metal_ok &= any((not r.get("matched")) or r.get("jaccard", 1.0) < 1.0 for r in cn["rows"])
        ok_all &= metal_ok

        extra_bits = []
        if "covalent_intra" in meta:
            cov = metric_covalent_intra(atoms, *meta["covalent_intra"])
            cov_ok = cov["n_copies"] > 0 and cov["n_bonded"] == cov["n_copies"]
            ok_all &= cov_ok
            extra_bits.append(f"cov={cov['n_bonded']}/{cov['n_copies']}")
        if "nac" in meta:
            sv = nac_sensitivity(atoms, *meta["nac"])
            nac_ok = bool(sv.get("ok") and sv["spread_A"] is not None and sv["flip_at_A"] == 3.6)
            ok_all &= nac_ok
            extra_bits.append(f"nac={sv['d_min_A']}-{sv['d_max_A']}A (flip@{sv['flip_at_A']}A)")

        status = "PASS" if (pos_ok and neg_ok and stereo_ok and metal_ok) else "FAIL"
        suffix = ("  " + "  ".join(extra_bits)) if extra_bits else ""
        log(
            f"  {status}  {pdb_id} ({meta['name']}): "
            f"rmsd={r_pos.get('rmsd_A')}/{r_neg.get('rmsd_A')}A  "
            f"cip={labels or 'achiral'}->{labels_m or 'achiral'}  "
            f"metal_ok={metal_ok}{suffix}"
        )

    log("selftest: PASS" if ok_all else "selftest: FAIL")
    return 0 if ok_all else 1
