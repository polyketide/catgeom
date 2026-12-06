"""Unit and regression tests for catgeom across the public HKAS PDB structures."""
from __future__ import annotations

from pathlib import Path

from catgeom import (
    compare_metal,
    evaluate_complex,
    ligand_copies,
    metric_covalent_intra,
    metric_metal,
    metric_nac,
    metric_rmsd,
    metric_stereo,
    mirror,
    nac_sensitivity,
    near_attack_geometry,
    perturb,
    read_cif_atoms,
    selftest,
)

EXAMPLES = Path(__file__).resolve().parents[1] / "examples" / "hkas"


def _load(pdb_id: str):
    return read_cif_atoms(EXAMPLES / f"{pdb_id}.cif.gz")


def test_selftest_passes():
    assert selftest(struct_dir=EXAMPLES, quiet=True) == 0


def test_rmsd_positive_and_negative_controls():
    atoms = _load("8X3X")
    (_, _), lig = ligand_copies(atoms, "ENO", heavy_only=True)[0]
    pos = metric_rmsd(lig, lig)
    neg = metric_rmsd(lig, perturb(lig, shift=2.0))
    assert pos["ok"] is True and pos["rmsd_A"] == 0.0
    assert neg["ok"] is True and neg["rmsd_A"] == 2.0


def test_stereo_detects_chirality_inversion_on_8xod():
    atoms = _load("8XOD")
    (_, _), lig_h = ligand_copies(atoms, "A1LX0", heavy_only=False)[0]
    orig = metric_stereo(lig_h)
    inv = metric_stereo(mirror(lig_h))
    assert orig["ok"] is True and [c["label"] for c in orig["centres"]] == ["R"]
    assert inv["ok"] is True and [c["label"] for c in inv["centres"]] == ["S"]


def test_metal_coordination_water_toggle_and_shift_detection():
    atoms = _load("8X3X")
    with_hoh = metric_metal(atoms, exclude_water=False)
    no_hoh = metric_metal(atoms, exclude_water=True)
    assert [m["n_coord"] for m in with_hoh["metals"]] == [6, 6]
    assert [m["n_coord"] for m in no_hoh["metals"]] == [5, 5]

    shifted = [
        ({**a, "xyz": (a["xyz"][0] + 1.5, a["xyz"][1], a["xyz"][2])}
         if a["resn"] == "MG" and a["elem"] == "MG" else a)
        for a in atoms
    ]
    cmp_pos = compare_metal(atoms, atoms, exclude_water=True)
    cmp_neg = compare_metal(atoms, shifted, exclude_water=True)
    assert all(r["jaccard"] == 1.0 for r in cmp_pos["rows"])
    assert any(r["jaccard"] < 1.0 for r in cmp_neg["rows"])


def test_covalent_intra_bond_across_all_copies_of_8xod():
    atoms = _load("8XOD")
    cov = metric_covalent_intra(atoms, "A1LX0", "C2", "C8")
    assert cov["ok"] is True
    assert cov["n_copies"] == 3
    assert cov["n_bonded"] == 3
    assert all(c["d_A"] == 1.58 for c in cov["copies"])


def test_nac_sensitivity_reveals_chain_spread_in_8x3x():
    atoms = _load("8X3X")
    nac = metric_nac(atoms, "TPP:C2", "ENO:C2", d_max=4.0)
    assert nac["ok"] is True and nac["d_A"] == 3.5

    sv = nac_sensitivity(atoms, "TPP:C2", "ENO:C2")
    assert sv["ok"] is True
    assert sv["d_min_A"] == 3.5 and sv["d_max_A"] == 3.6
    assert sv["spread_A"] == 0.1
    assert sv["flip_at_A"] == 3.6
    assert len(sv["blind_to"]) >= 4


def test_evaluate_complex_flags_missing_ligand():
    report = evaluate_complex(EXAMPLES / "8X3X.cif.gz", EXAMPLES / "8X3X.cif.gz", "NO_SUCH_LIG")
    assert report["rmsd"]["ok"] is False
    assert report["stereo"]["ok"] is False


def test_near_attack_geometry_burgi_dunitz_and_prochiral_face(tmp_path: Path):
    import math

    # 1. Real HKAS structure 8X3X (TPP:C2 attacking ENO:C2; raw distance ~3.504 A -> NAC at d_max=3.6 A)
    r_real = near_attack_geometry(EXAMPLES / "8X3X.cif.gz", "A/TPP:C2", "A/ENO:C2", d_max=3.6)
    assert r_real["ok"] is True
    assert r_real["attack_distance"] == 3.5
    assert r_real["near_attack_conformation"] is True
    assert "face" in r_real

    # 2. Synthetic carbonyl electrophile in XY plane: E=C(0,0,0), O=(1.22,0,0), C1=(-0.75,1.30,0), C2=(-0.75,-1.30,0)
    # Place Nu at d=3.00 A making exact 107.0 deg angle with C=O (+X axis), above plane (+Z) vs below (-Z)
    theta = math.radians(107.0)
    nx = 3.00 * math.cos(theta)
    nz = 3.00 * math.sin(theta)
    pdb_pos = tmp_path / "nac_pos.pdb"
    pdb_neg = tmp_path / "nac_neg.pdb"
    base_lines = [
        f"HETATM    1  C   SUB A   1    {0.0:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00 15.00           C",
        f"HETATM    2  O   SUB A   1    {1.22:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00 15.00           O",
        f"HETATM    3  C1  SUB A   1    {-0.75:8.3f}{1.30:8.3f}{0.0:8.3f}  1.00 15.00           C",
        f"HETATM    4  C2  SUB A   1    {-0.75:8.3f}{-1.30:8.3f}{0.0:8.3f}  1.00 15.00           C",
    ]
    pdb_pos.write_text(
        "\n".join(base_lines + [f"ATOM      5  OG  SER A 195    {nx:8.3f}{0.0:8.3f}{nz:8.3f}  1.00 15.00           O"]) + "\n",
        encoding="utf-8",
    )
    pdb_neg.write_text(
        "\n".join(base_lines + [f"ATOM      5  OG  SER A 195    {nx:8.3f}{0.0:8.3f}{-nz:8.3f}  1.00 15.00           O"]) + "\n",
        encoding="utf-8",
    )

    gp = near_attack_geometry(pdb_pos, {"resn": "SER", "atom": "OG"}, {"resn": "SUB", "atom": "C"}, {"resn": "SUB", "atom": "O"})
    gn = near_attack_geometry(pdb_neg, "SER:OG", "SUB:C", "SUB:O")
    assert gp["ok"] and gn["ok"]
    assert gp["burgi_dunitz_angle"] == 107.0 and gp["bd_deviation_from_ideal"] == 0.0
    assert gp["near_attack_conformation"] is True
    assert gp["face"]["approach_side"] != gn["face"]["approach_side"]
