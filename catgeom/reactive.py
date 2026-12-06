"""Reactive active-site geometry: Bürgi–Dunitz attack angle and prochiral-face orientation.

Extends ``catgeom`` beyond scalar donor···acceptor distance windows by measuring:
  - ``attack_distance``: d(Nu···E) in Å;
  - ``burgi_dunitz_angle``: ∠(Nu–C=O) trajectory angle (ideal ~107°, Bürgi, Dunitz & Shefter,
    *J. Am. Chem. Soc.* 1973, 95, 5065);
  - ``near_attack_conformation``: joint distance (<= 3.5 Å) and angular (107 ± 20°) NAC test;
  - ``face``: signed perpendicular distance of the nucleophile from the sp2 plane of the
    electrophile's bonded heavy-atom substituents (+normal vs -normal), identifying which
    prochiral face is presented without guessing CIP Re/Si labels when priorities are unknown.
"""
from __future__ import annotations

import gzip
import math
from pathlib import Path
from typing import Any

from .evaluator import angle_deg, dist, read_cif_atoms

BD_IDEAL_DEG = 107.0
BD_TOL_DEG = 20.0
NAC_DIST_MAX_A = 3.5


def read_pdb_atoms(path: str | Path) -> list[dict[str, Any]]:
    """Parse fixed-width ATOM/HETATM records from a PDB (or .pdb.gz) file."""
    p = Path(path)
    if p.suffix == ".gz":
        with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
            lines = fh.read().splitlines()
    else:
        lines = p.read_text(encoding="utf-8", errors="replace").splitlines()
    atoms: list[dict[str, Any]] = []
    for ln in lines:
        rec = ln[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        alt = ln[16:17].strip() or "."
        if alt not in (".", "A", "1"):
            continue
        try:
            xyz = (float(ln[30:38]), float(ln[38:46]), float(ln[46:54]))
        except ValueError:
            continue
        name = ln[12:16].strip()
        elem = (ln[76:78].strip() or "".join(c for c in name if c.isalpha())[:1]).upper()
        atoms.append({
            "group": rec,
            "elem": elem,
            "name": name,
            "resn": ln[17:20].strip().upper(),
            "chain": ln[21:22].strip(),
            "resi": ln[22:26].strip(),
            "alt": alt,
            "xyz": xyz,
        })
    return atoms


def read_structure_atoms(source: str | Path | list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Load atoms from mmCIF (.cif/.cif.gz), PDB (.pdb/.pdb.gz), or an existing atom list."""
    if isinstance(source, list):
        return source
    p = Path(source)
    name_low = p.name.lower()
    if name_low.endswith((".cif", ".cif.gz", ".mmcif", ".mmcif.gz")):
        return read_cif_atoms(p)
    return read_pdb_atoms(p)


def _parse_selector(sel: dict[str, Any] | str) -> dict[str, Any] | None:
    if isinstance(sel, str):
        # Accept 'RESN:ATOM' or 'CHAIN/RESN:ATOM'
        chain = None
        rest = sel.strip()
        if "/" in rest:
            chain, _, rest = rest.partition("/")
        resn, sep, atom = rest.partition(":")
        if not sep or not resn or not atom:
            return None
        d: dict[str, Any] = {"resn": resn.strip().upper(), "atom": atom.strip()}
        if chain:
            d["chain"] = chain.strip()
        return d
    if isinstance(sel, dict) and "atom" in sel and ("resn" in sel or "resi" in sel):
        return sel
    return None


def _find_atom(atoms: list[dict[str, Any]], sel: dict[str, Any] | str) -> tuple[dict[str, Any] | None, str | None]:
    parsed = _parse_selector(sel)
    if parsed is None:
        return None, f"selector must be {{'resn'|'resi': ..., 'atom': ...}} or 'RESN:ATOM', got {sel!r}"
    cand = [a for a in atoms if a["name"] == str(parsed["atom"]).strip()]
    if "resi" in parsed and parsed["resi"] is not None:
        cand = [a for a in cand if str(a["resi"]).strip() == str(parsed["resi"]).strip()]
    if "resn" in parsed and parsed["resn"] is not None:
        cand = [a for a in cand if a["resn"] == str(parsed["resn"]).strip().upper()]
    if "chain" in parsed and parsed["chain"] is not None:
        cand = [a for a in cand if a["chain"] == str(parsed["chain"]).strip()]
    if not cand:
        return None, f"no atom matched {sel!r}"
    return cand[0], None


def _cross(u: list[float], v: list[float]) -> list[float]:
    return [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ]


def near_attack_geometry(
    source: str | Path | list[dict[str, Any]],
    nucleophile: dict[str, Any] | str,
    electrophile: dict[str, Any] | str,
    carbonyl_o: dict[str, Any] | str | None = None,
    *,
    d_max: float = NAC_DIST_MAX_A,
    bd_ideal: float = BD_IDEAL_DEG,
    bd_tol: float = BD_TOL_DEG,
) -> dict[str, Any]:
    """Measure nucleophilic attack distance, Bürgi–Dunitz angle, NAC verdict, and prochiral face."""
    if not isinstance(source, list):
        p = Path(source)
        if not p.is_file():
            return {"ok": False, "error": f"no such file: {source}", "note": "flag"}
    try:
        atoms = read_structure_atoms(source)
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "error": f"parse failed ({type(exc).__name__}): {exc}", "note": "flag"}

    nu, err1 = _find_atom(atoms, nucleophile)
    ele, err2 = _find_atom(atoms, electrophile)
    if err1 or err2 or nu is None or ele is None:
        return {"ok": False, "error": err1 or err2, "note": "flag"}

    d = dist(nu["xyz"], ele["xyz"])
    out: dict[str, Any] = {
        "ok": True,
        "nucleophile": f"{nu['resn']}{nu['resi']}:{nu['name']}",
        "electrophile": f"{ele['resn']}{ele['resi']}:{ele['name']}",
        "attack_distance": round(d, 2),
    }

    bd = None
    if carbonyl_o is not None:
        ox, err3 = _find_atom(atoms, carbonyl_o)
        if err3 or ox is None:
            return {"ok": False, "error": err3, "note": "flag"}
        raw_ang = angle_deg(nu["xyz"], ele["xyz"], ox["xyz"])
        if raw_ang is not None:
            bd = round(raw_ang, 1)
            out["carbonyl_o"] = f"{ox['resn']}{ox['resi']}:{ox['name']}"
            out["burgi_dunitz_angle"] = bd
            out["bd_deviation_from_ideal"] = round(abs(bd - bd_ideal), 1)

    nac_dist_ok = d <= d_max
    nac_ang_ok = (bd is None) or (abs(bd - bd_ideal) <= bd_tol)
    out["near_attack_conformation"] = bool(nac_dist_ok and nac_ang_ok)
    out["nac_detail"] = {
        f"distance_ok(<={d_max:.1f} A)": nac_dist_ok,
        f"angle_ok({bd_ideal:.0f}+/-{bd_tol:.0f} deg)": None if bd is None else nac_ang_ok,
    }

    # Prochiral face: signed normal projection onto the electrophile's bonded heavy-atom plane
    neigh: list[tuple[float, dict[str, Any]]] = []
    for a in atoms:
        if a is ele or a["elem"] == "H":
            continue
        dd = dist(a["xyz"], ele["xyz"])
        if 0.4 < dd < 1.9:
            neigh.append((dd, a))
    neigh.sort(key=lambda t: t[0])
    subs = [a for _, a in neigh][:3]
    if len(subs) >= 2:
        ex, ey, ez = ele["xyz"]
        p1 = [subs[0]["xyz"][i] - ele["xyz"][i] for i in range(3)]
        p2 = [subs[1]["xyz"][i] - ele["xyz"][i] for i in range(3)]
        nvec = _cross(p1, p2)
        nn = math.sqrt(sum(c * c for c in nvec))
        if nn > 1e-6:
            v_nu = [nu["xyz"][0] - ex, nu["xyz"][1] - ey, nu["xyz"][2] - ez]
            side = sum(v_nu[i] * (nvec[i] / nn) for i in range(3))
            side_lbl = "+normal" if side >= 0.0 else "-normal"
            sub_names = "/".join(s["name"] for s in subs)
            out["face"] = {
                "substituents": [f"{s['resn']}{s['resi']}:{s['name']}" for s in subs],
                "nu_perpendicular_from_plane_A": round(abs(side), 2),
                "approach_side": side_lbl,
                "note": (
                    f"Nu approaches on the {side_lbl!r} side of the {sub_names} plane. "
                    "Mapping +/-normal to Re/Si requires substituent CIP priorities."
                ),
            }

    out["note"] = (
        "Geometric readout (attack distance, Burgi-Dunitz angle, NAC window, and signed prochiral face). "
        "Record coordinate provenance (crystal complex vs docked pose vs MD frame)."
    )
    return out
