# catgeom

[![ci](https://github.com/polyketide/catgeom/actions/workflows/ci.yml/badge.svg)](https://github.com/polyketide/catgeom/actions/workflows/ci.yml) [![webapp](https://img.shields.io/badge/Web_App-Live_(Zero--Install_·_EN%2F日本語)-2563eb)](https://polyketide.github.io/catgeom/)

A CPU-only, five-metric evaluator for **catalytic geometry** in predicted enzyme–ligand complexes.

Heavy-atom ligand RMSD alone is a weak proxy for whether a predicted pose can actually react. A model can
hit sub-2 Å RMSD while inverting a ligand stereocenter, dropping a catalytic metal ligand, breaking a
covalent intermediate, or missing the near-attack conformation (NAC). `catgeom` evaluates all five layers
explicitly, flags missing inputs rather than fabricating scores, and reports the threshold sensitivity and
unconstrained degrees of freedom of every NAC check.

## Quick Demo (Input → Command → Output)

| Step | Clickable sample file(s) | Format & contents |
| :--- | :--- | :--- |
| **Input** | [`examples/hkas/8X3X.cif.gz`](examples/hkas/8X3X.cif.gz) · [`examples/hkas/8XOD.cif.gz`](examples/hkas/8XOD.cif.gz) | Public X-ray mmCIF complexes (`BbmA–ThDP–ENO–Mg²⁺` and `CsmA` covalent adduct `A1LX0`) |
| **Runner** | [`examples/demo/run_demo.sh`](examples/demo/run_demo.sh) | Reproducible CLI evaluation script |
| **Output** | [`examples/demo/8X3X_eval_output.json`](examples/demo/8X3X_eval_output.json) · [`8X3X_eval_summary.txt`](examples/demo/8X3X_eval_summary.txt) · [`8XOD_covalent_stereo.txt`](examples/demo/8XOD_covalent_stereo.txt) | 6-layer JSON & summary report: unaligned RMSD, 3D CIP `R/S`, `Mg²⁺` shell Jaccard, covalent bond lengths, NAC sensitivity & Bürgi–Dunitz face |

```bash
catgeom --ref examples/hkas/8X3X.cif.gz --pred examples/hkas/8X3X.cif.gz \
  --lig ENO --nac "TPP:C2,ENO:C2" --attack "A/TPP:C2,A/ENO:C2" --json > examples/demo/8X3X_eval_output.json
```

![catgeom CLI terminal run screenshot](examples/demo/terminal_demo.png)


### Interactive HTML: Choose Mode A (Browser) or Mode B (CLI `--html`)

- **Mode A (Zero-Install Browser App)**: **[▶ Open Interactive Browser Viewer (`https://polyketide.github.io/catgeom/`)](https://polyketide.github.io/catgeom/)** — zero-install interactive browser inspector with `EN / 日本語` toggle.
- **Mode B (Offline Single-File HTML from CLI)**: generate a zero-CDN standalone interactive file ([`examples/demo/8X3X_eval_report.html`](examples/demo/8X3X_eval_report.html)) for local review or automated pipelines:

```bash
catgeom --ref examples/hkas/8X3X.cif.gz --pred examples/hkas/8X3X.cif.gz --lig ENO --nac "TPP:C2,ENO:C2" --html examples/demo/8X3X_eval_report.html
```

![catgeom interactive browser web app preview](examples/demo/webapp_preview.png)

## The five metrics

| # | Metric | What it checks | Failure mode it catches |
| :---: | :--- | :--- | :--- |
| 1 | **Symmetry-aware unaligned RMSD** | RDKit `CalcRMS` with 3D-inferred connectivity (never superposed via `GetBestRMS`) | Rigid pose shift without penalizing symmetric functional-group swaps |
| 2 | **3D-computed CIP stereochemistry** | Direct 3D bond perception + CIP `R/S` assignment with hydrogens retained | Enantiomer / diastereomer inversion hidden by low heavy-atom RMSD |
| 3 | **Metal coordination shell** | First-shell ligand Jaccard (`<= 2.8 Å`), reported both excluding and including waters | Missing coordinating residues without falsely penalizing omitted crystallographic waters |
| 4 | **Covalent bond check** | Inter-residue and intra-ligand bond lengths (`[1.3, 1.9] Å`) across all copies | Broken cofactor–substrate covalent intermediates |
| 5 | **NAC distance + sensitivity sweep** | Per-copy bond-forming distance, `3.0–5.0 Å` threshold sweep, and explicit blind DOFs | Binary pass/fail cutoffs that flip between chains of the same crystal |
| 6 | **Bürgi–Dunitz trajectory & prochiral face** (`v0.2.0`) | Attack angle $\angle(\text{Nu–C=O})$ vs `107°` ideal + signed normal projection onto the electrophile's $sp^2$ substituent plane | Productive distance with non-productive trajectory or inverted prochiral face (`+normal` vs `-normal`) |

## Install

Requires Python >= 3.10 and RDKit.

```bash
pip install git+https://github.com/polyketide/catgeom
catgeom --selftest
```

## Worked offline benchmark (HKAS public PDB suite)

The repository bundles four public X-ray structures of the ThDP-dependent enzymes CsmA and BbmA
(Ma et al., *Nature Chemistry* **2025**, *17*, 1107–1118; DOI `10.1038/s41557-025-01822-y`) as compressed
mmCIF files under `examples/hkas/` so `--selftest` and `pytest` run completely offline in ~1 second:

| PDB | Complex | Layer | `Mg²⁺` coord (no HOH / +HOH) | Key measured output |
| :---: | :--- | :--- | :---: | :--- |
| `8X3Z` | CsmA–ThDP | Cofactor + metal | `[7]` / `[7]` | Self RMSD `0.0 Å`, +2 Å shift `2.0 Å`, 1.5 Å metal shift caught |
| `8X3Y` | BbmA–ThDP | Cofactor + metal | `[5, 5]` / `[6, 6]` | Explicit 1-water difference between solvent modes |
| `8X3X` | BbmA–ThDP–HPPA | Cofactor + metal + substrate | `[5, 5]` / `[6, 6]` | `TPP:C2···ENO:C2` = **`3.5 Å` (chain A) vs `3.6 Å` (chain B)**; full-copy flip at `3.6 Å` |
| `8XOD` | BbmA G484F–ThDP–CBOA | Cofactor + metal + covalent | `[4, 5, 5]` / `[4, 5, 5]` | CIP `['R']` → mirror `['S']`; intra-adduct `A1LX0:C2–C8` = `1.58 Å` (3/3 copies) |

The `8X3X` entry illustrates why `catgeom` refuses binary NAC labels: at a `3.5 Å` cutoff, chain A passes
while chain B fails (`1/2` copies) inside the **same** crystal structure. `nac_sensitivity()` therefore
emits per-copy distances, the threshold sweep, the flip threshold, and the four coordinates unconstrained
by a single-distance window (attack angle, prochiral face, cofactor conformation, and solvent network).

![NAC threshold sensitivity sweep on PDB 8X3X generated by catgeom](examples/hkas_nac_sensitivity.svg)

*Generated offline by `catgeom.plot.write_nac_sweep_svg()` directly from `examples/hkas/8X3X.cif.gz`.*

## CLI & Python usage

```bash
# Evaluate a predicted mmCIF against a crystal reference
catgeom \
  --ref examples/hkas/8X3X.cif.gz \
  --pred examples/hkas/8X3X.cif.gz \
  --lig ENO \
  --nac TPP:C2,ENO:C2 \
  --json
```

```python
from catgeom import evaluate_complex

report = evaluate_complex(
    "examples/hkas/8XOD.cif.gz",
    "examples/hkas/8XOD.cif.gz",
    "A1LX0",
    covalent_intra=("A1LX0", "C2", "C8"),
)
print(report["rmsd"]["rmsd_A"], report["stereo"]["centres"], report["covalent_intra"]["n_bonded"])
```

## License

MIT. See [LICENSE](LICENSE).
