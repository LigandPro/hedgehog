"""Preset catalog for FunnelKit across chemical modalities and project stages."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any


@dataclass(frozen=True)
class FunnelPreset:
    """Declarative filtering, modality exemption, and ranking policy."""

    name: str
    description: str
    target_modalities: tuple[str, ...]
    descriptor_bounds: dict[str, tuple[float | None, float | None]]
    allowed_atoms: tuple[str, ...]
    allow_metals: bool = False
    require_single_fragment: bool = True
    enforce_pains: bool = True
    enforce_nibr: bool = True
    nibr_max_severity: int = 10
    enforce_lilly: bool = True
    lilly_demerit_cutoff: int = 160
    enforce_molgraph: bool = True
    molgraph_max_severity: int = 5
    enforce_protecting_groups: bool = True
    max_undefined_stereo: int = 2
    enable_warhead_masking: bool = False
    check_metal_charge_conservation: bool = False
    preserve_invalid_rows: bool = True
    compute_modern_medchem: bool = True
    compute_stock_triage: bool = True
    compute_cro_flags: bool = True
    ranking_weights: dict[str, float] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        payload = asdict(self)
        payload["target_modalities"] = list(self.target_modalities)
        payload["allowed_atoms"] = list(self.allowed_atoms)
        payload["descriptor_bounds"] = {
            key: [low, high] for key, (low, high) in self.descriptor_bounds.items()
        }
        return payload


_SMALL_MOL_ATOMS = ("C", "N", "O", "S", "F", "Cl", "Br", "I", "P", "H", "B", "Si")
_RLT_ATOMS = _SMALL_MOL_ATOMS + (
    "Lu",
    "Ac",
    "Ga",
    "In",
    "Cu",
    "Zr",
    "Pb",
    "Y",
    "Tc",
    "Re",
    "Gd",
    "La",
    "Bi",
    "Sc",
    "Tb",
    "Sm",
)


PRESETS: dict[str, FunnelPreset] = {
    "hit-triage": FunnelPreset(
        name="hit-triage",
        description=(
            "Balanced early-discovery triage calibrated on ZINC250k+ChEMBL34 bounds "
            "with low-noise hard gates (PAINS, NIBR<10, Lilly<160, MolGraph<5, "
            "protecting groups, undefined stereocenters<=2)."
        ),
        target_modalities=("small_molecule",),
        descriptor_bounds={
            "mw": (164.0, 603.0),
            "clogp": (-2.2, 5.5),
            "tpsa": (7.0, 183.0),
            "hbd": (0.0, 5.0),
            "hba": (0.0, 11.0),
            "rotb": (0.0, 10.0),
            "n_heavy_atoms": (11.0, 43.0),
            "n_rings": (0.0, 7.0),
            "n_arom_rings": (0.0, 5.0),
            "qed": (0.17, 1.0),
        },
        allowed_atoms=_SMALL_MOL_ATOMS,
        ranking_weights={
            "qed": 0.30,
            "sa_desirability": 0.20,
            "stock_bonus": 0.20,
            "alert_cleanliness": 0.20,
            "modern_motif_bonus": 0.10,
        },
    ),
    "lead-opt": FunnelPreset(
        name="lead-opt",
        description=(
            "Tighter medicinal-chemistry lead optimization envelope favoring oral "
            "drug-like properties, low lipophilicity risk, and clean liability profiles."
        ),
        target_modalities=("small_molecule",),
        descriptor_bounds={
            "mw": (200.0, 500.0),
            "clogp": (-1.0, 4.5),
            "tpsa": (20.0, 140.0),
            "hbd": (0.0, 4.0),
            "hba": (0.0, 10.0),
            "rotb": (0.0, 8.0),
            "n_heavy_atoms": (14.0, 36.0),
            "n_rings": (1.0, 5.0),
            "n_arom_rings": (0.0, 4.0),
            "qed": (0.35, 1.0),
        },
        allowed_atoms=_SMALL_MOL_ATOMS,
        lilly_demerit_cutoff=120,
        max_undefined_stereo=1,
        ranking_weights={
            "qed": 0.30,
            "sa_desirability": 0.20,
            "stock_bonus": 0.15,
            "alert_cleanliness": 0.25,
            "modern_motif_bonus": 0.10,
        },
    ),
    "fragment-ro3": FunnelPreset(
        name="fragment-ro3",
        description=(
            "Fragment-based drug discovery Rule-of-3 profile (MW<=300, cLogP<=3, "
            "HBD<=3, HBA<=3, RotB<=3, TPSA<=60) with low-noise reactivity gates."
        ),
        target_modalities=("fragment", "small_molecule"),
        descriptor_bounds={
            "mw": (90.0, 300.0),
            "clogp": (-2.0, 3.0),
            "tpsa": (0.0, 60.0),
            "hbd": (0.0, 3.0),
            "hba": (0.0, 3.0),
            "rotb": (0.0, 3.0),
            "n_heavy_atoms": (6.0, 22.0),
            "n_rings": (0.0, 3.0),
            "n_arom_rings": (0.0, 2.0),
        },
        allowed_atoms=_SMALL_MOL_ATOMS,
        max_undefined_stereo=1,
        ranking_weights={
            "qed": 0.25,
            "sa_desirability": 0.25,
            "stock_bonus": 0.25,
            "alert_cleanliness": 0.25,
        },
    ),
    "covalent": FunnelPreset(
        name="covalent",
        description=(
            "Intentional covalent inhibitor profile: masks strictly one target "
            "warhead during alert evaluation so the intended electrophile passes "
            "while second extraneous electrophiles and PAINS cores are still caught."
        ),
        target_modalities=("covalent", "small_molecule"),
        descriptor_bounds={
            "mw": (160.0, 650.0),
            "clogp": (-2.0, 5.5),
            "tpsa": (15.0, 180.0),
            "hbd": (0.0, 5.0),
            "hba": (0.0, 11.0),
            "rotb": (0.0, 10.0),
            "n_heavy_atoms": (11.0, 48.0),
        },
        allowed_atoms=_SMALL_MOL_ATOMS,
        enable_warhead_masking=True,
        lilly_demerit_cutoff=180,
        ranking_weights={
            "qed": 0.25,
            "sa_desirability": 0.20,
            "stock_bonus": 0.15,
            "alert_cleanliness": 0.30,
            "modern_motif_bonus": 0.10,
        },
    ),
    "macrocycle-bro5": FunnelPreset(
        name="macrocycle-bro5",
        description=(
            "Beyond-Rule-of-5 macrocycle and PROTAC profile: expands physicochemical "
            "envelopes and relaxes Lilly/PAINS deletion to diagnostic scoring."
        ),
        target_modalities=("macrocycle", "protac"),
        descriptor_bounds={
            "mw": (350.0, 1200.0),
            "clogp": (-3.0, 7.5),
            "tpsa": (40.0, 280.0),
            "hbd": (0.0, 8.0),
            "hba": (0.0, 18.0),
            "rotb": (0.0, 20.0),
            "n_heavy_atoms": (24.0, 90.0),
        },
        allowed_atoms=_SMALL_MOL_ATOMS,
        enforce_lilly=False,
        enforce_molgraph=False,
        max_undefined_stereo=4,
        ranking_weights={
            "qed": 0.15,
            "sa_desirability": 0.25,
            "stock_bonus": 0.20,
            "alert_cleanliness": 0.25,
            "modern_motif_bonus": 0.15,
        },
    ),
    "peptide-rlt": FunnelPreset(
        name="peptide-rlt",
        description=(
            "Cyclic/linear peptides and radiopharmaceutical (RLT) chelator conjugates: "
            "disables small-molecule Ro5/PAINS/Lilly blind deletion, permits radiometals, "
            "and enforces formal charge conservation checks on chelator complexes."
        ),
        target_modalities=("peptide", "rlt_chelator", "macrocycle"),
        descriptor_bounds={
            "mw": (200.0, 3500.0),
            "tpsa": (40.0, 1200.0),
            "hbd": (0.0, 40.0),
            "hba": (0.0, 60.0),
            "rotb": (0.0, 60.0),
        },
        allowed_atoms=_RLT_ATOMS,
        allow_metals=True,
        require_single_fragment=False,
        enforce_pains=False,
        enforce_nibr=False,
        enforce_lilly=False,
        enforce_molgraph=False,
        enforce_protecting_groups=True,
        max_undefined_stereo=8,
        check_metal_charge_conservation=True,
        ranking_weights={
            "alert_cleanliness": 0.40,
            "sa_desirability": 0.30,
            "stock_bonus": 0.30,
        },
    ),
    "cns": FunnelPreset(
        name="cns",
        description=(
            "Central nervous system (BBB-penetrant) profile emphasizing CNS MPO>=4.0, "
            "MW<=450, TPSA<=90, HBD<=3, and moderate lipophilicity."
        ),
        target_modalities=("small_molecule",),
        descriptor_bounds={
            "mw": (150.0, 450.0),
            "clogp": (0.0, 4.5),
            "tpsa": (10.0, 90.0),
            "hbd": (0.0, 3.0),
            "hba": (0.0, 8.0),
            "rotb": (0.0, 8.0),
            "n_heavy_atoms": (10.0, 33.0),
            "cns_mpo": (3.5, 6.0),
        },
        allowed_atoms=_SMALL_MOL_ATOMS,
        lilly_demerit_cutoff=140,
        max_undefined_stereo=1,
        ranking_weights={
            "cns_mpo_norm": 0.35,
            "qed": 0.20,
            "sa_desirability": 0.15,
            "stock_bonus": 0.10,
            "alert_cleanliness": 0.20,
        },
    ),
    "gen-audit": FunnelPreset(
        name="gen-audit",
        description=(
            "Generative model benchmark audit: preserves invalid/empty input rows in "
            "denominators, computes modern-medchem motif saturation and topology "
            "diversity, and applies calibrated ZINC250k+ChEMBL34 hit-triage gates."
        ),
        target_modalities=("small_molecule",),
        descriptor_bounds={
            "mw": (164.0, 603.0),
            "clogp": (-2.2, 5.5),
            "tpsa": (7.0, 183.0),
            "hbd": (0.0, 5.0),
            "hba": (0.0, 11.0),
            "rotb": (0.0, 10.0),
            "n_heavy_atoms": (11.0, 43.0),
            "n_rings": (0.0, 7.0),
            "n_arom_rings": (0.0, 5.0),
            "qed": (0.17, 1.0),
        },
        allowed_atoms=_SMALL_MOL_ATOMS,
        preserve_invalid_rows=True,
        compute_modern_medchem=True,
        ranking_weights={
            "qed": 0.25,
            "sa_desirability": 0.20,
            "stock_bonus": 0.15,
            "alert_cleanliness": 0.20,
            "modern_motif_bonus": 0.20,
        },
    ),
}


def get_preset(name: str) -> FunnelPreset:
    """Return a named FunnelPreset or raise KeyError with available names."""
    key = name.strip().lower()
    if key not in PRESETS:
        available = ", ".join(sorted(PRESETS))
        raise KeyError(f"Unknown preset {name!r}. Available presets: {available}")
    return PRESETS[key]


def list_presets() -> list[FunnelPreset]:
    """Return all registered presets in deterministic order."""
    return [PRESETS[k] for k in PRESETS]
