---
name: funnelkit
description: "Run 5-axis modality-aware molecular filtering, Batch-0 3-point calibration, single-molecule inspection, stock/CRO pricing triage, CofoldKit/RetroKit/ADMETForge coupling, and Pareto shortlist selection via the FunnelKit CLI (built on HEDGEHOG)."
---

# FunnelKit — Agent-Ready Molecular Filtering & Ecosystem Triage

FunnelKit is the unified agent CLI inside `LigandPro/hedgehog` (`funnelkit` alongside `hedgehog` / `hedge`).

## 5-Axis Composable Policy Model

Instead of rigid monolithic presets, compose five orthogonal axes via CLI flags or a declarative `policy.toml`:
1. **Invariants (always hard):** sanitization, valence, no radicals, allowed elements, stereo-canonical dedup, metal-complex charge conservation, and Bredt bridgehead double-bond checks.
2. **Modality x Route:** `--modality {auto,fragment,small-molecule,covalent,macrocycle,protac,peptide,rlt-chelator}` x `--route {oral,cns,iv,topical,inhaled,chemical-probe}`. Hard gates enforce physical/compartment limits (e.g. `HBD<=3`, `TPSA<=115` for passive CNS); `MW`, `QED`, `PFI`, `CNS MPO`, and `IMHB` stay in ranking and Pareto selection.
3. **Six Separated Alert Families** (`hard_reject | soft_penalize | flag_counterscreen | off`): `chemical_instability` (30 protecting groups, MolGraph, ChEMBL 55k `RingSystems`, Bredt), `assay_interference` (PAINS, AlphaScreen, Luciferase, Frequent-Hitter, Chelator, Aggregation — filtered by `--assay`), `direct_electrophile` (single-warhead masking via `--allow-warhead`), `bioactivation_genotox` (strict Ames mutagens vs reactive metabolites), `developability_risk` (ionization/pKa, CAD phospholipidosis, hERG proxy, GSK `PFI`, phototoxicity, CNS acid), and `synthesis_cro` (DSC energetics, 1,2,3-oxadiazole, aryl-TMS, atropisomerism, SFC load, stock pricing).
4. **Stage x Assay:** `--stage {generative-rl,virtual-screen,hts-hit-triage,hit-to-lead,lead-opt}` x `--assay {unknown,biochemical,alphascreen,fluorescence,luciferase,spr,dsf,nmr,cell,xray}`. Use `--exempt-smarts <name_or_smarts>` (e.g. `hydroxamate`, `boronic_acid`, `phthalimide`) to protect intentional target pharmacophores by atom overlap.
5. **MedChem Ranking & Pareto:** `LLE`, `LE`, `PFI`, `CNS MPO`, `Fsp3`, `modern-medchem`, ADMETForge, CofoldKit, and RetroKit live in ranking, Pareto fronts, and MMP pairs.

## Core Commands

```bash
# 1. Environment, ChEMBL RingSystems, stocks, and Kit CLIs
funnelkit doctor --json

# 2. Synthesize transparent 5-axis policy.toml
funnelkit policy init --modality covalent --route cns --stage lead-opt --assay spr \
  --allow-warhead acrylamide --exempt-smarts boronic_acid --out policy.toml

# 3. Instant single-molecule / file inspection (no output folders)
funnelkit inspect "CC(=O)Oc1ccccc1C(=O)O" --json

# 4. 3-point Batch-0 calibration (actives + atom indices, decoys, built-in FDA drug FPR, unique_kills_by_rule)
funnelkit calibrate --actives actives.csv --decoys decoys.csv --policy policy.toml --out cal/ --json

# 5. Full deterministic run (default --preset auto infers batch modality; exact --out, honest denominator)
funnelkit run --mols library.csv --out run_01/ --policy policy.toml --crosscheck admetforge --json

# 6. Ecosystem coupling: CofoldKit & RetroKit export -> run on cluster/Fleet -> ingest with QC/audit
funnelkit export run_01/ --for cofoldkit --af3-json receptor.json --out cf_jobs/ --confidential --json
funnelkit ingest run_01/ --cofoldkit cf_out/ --json
funnelkit export run_01/ --for retrokit --top-n 20 --out rk_jobs/ --json
funnelkit ingest run_01/ --retrokit rk_reports/ --json

# 7. Diverse Pareto shortlist with protected OOD novelty quota & MMP pairs
funnelkit select run_01/ --n 24 --pareto --ood-quota 0.15 --max-per-scaffold 2 --max-per-cluster 2 --out shortlist/ --json
```

## Exit Codes & Safety Contracts
- `0`: full success.
- `2`: partial/degraded result (missing optional oracle, failed CofoldKit engine, or RetroKit silent failure such as empty `round_trip` or all-`unscored` `evidence`).
- `1`: hard input, policy, or environment error.
- Commercial mode blocks AlphaFold 3 in CofoldKit export (`-bop` default) and passes `--commercial-only` to ADMETForge `predict-kit`.
- RetroKit export blocks `molab`/`colab`/`kaggle` pools, bypasses peptides to SPPS, and strips commercial RLT chelators to their organic targeting vector.
