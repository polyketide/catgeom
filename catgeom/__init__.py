"""catgeom — five-metric CPU evaluator for catalytic geometry in enzyme-ligand complexes."""

__version__ = "0.1.0"

from .evaluator import (  # noqa: F401
    COORD_MAX,
    COVALENT_MAX,
    METALS,
    WATERS,
    compare_metal,
    evaluate_complex,
    ligand_atoms,
    ligand_copies,
    metal_shells,
    metric_covalent,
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
