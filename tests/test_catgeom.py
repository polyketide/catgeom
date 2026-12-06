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
