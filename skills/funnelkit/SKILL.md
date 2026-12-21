---
name: funnelkit
description: "Run 5-axis modality-aware molecular filtering, evidence-tiered medchem alerts, lenient/standard/strict policy comparison, multi-strategy & Pareto shortlist selection, reproducible scaffold-split validation, and optional CofoldKit/RetroKit/PredictKit coupling via the FunnelKit CLI (built on HEDGEHOG)."
---

# FunnelKit — Agent-Ready Molecular Filtering & Ecosystem Triage

FunnelKit is the unified agent CLI inside `LigandPro/hedgehog` (`funnelkit` alongside `hedgehog` / `hedge`).

## Required run checks

- Check `funnelkit version --json` and `doctor` first (1.1.51+ for 4-tier alerts, `compare-policies`, multi-strategy `select`, and `benchmark`). Require unique text IDs. Separate mixed modalities before filtering; auto infers one profile, not experimental context.
- Before committing to strict filtering on a new library, run `funnelkit compare-policies --mols library.csv [--actives actives.csv] --standalone --json` to compare **lenient**, **standard**, and **strict** profiles side by side on active loss, scaffold/cluster diversity, and downstream verification cost (CofoldKit GPU-h, RetroKit CASP load, procurement cost, actionable counterscreens).
- Use a fresh output directory after any input or policy change. Never trust an old cache. Only use `--resume` for matching, intact local runs without changing external data.
- Compare IDs, structures and counts before export and after ingest. Inspect partial results. Export is not inference, synthesis or experimental evidence. Never describe reference-panel rejection as a validated false-positive rate.

FunnelKit needs no other Kit. Use `run --standalone` to ignore site data. Enable optional external PredictKit only on request with `--crosscheck predict-kit` instead of `--standalone` (installed CLI: `predict-kit`; legacy `admetforge` supported; optional `--predict-endpoint ID` and `FUNNELKIT_PREDICT_KIT_CATALOG`). Export the selected CSV when membership must match the shortlist. RetroKit needs externally planned routes before scoring.

## 4-Tier Alert Evidence Model (Never Treat All Flags Equally)

- **Tier 1 (`specific_violation`):** Bredt bridgehead double bonds, StrictGenotox direct Ames mutagens, residual protecting groups, unseen ChEMBL ring systems, severe MolGraph instability.
- **Tier 2 (`validated_risk`):** assay-relevant PAINS/interference, Lilly/NIBR/Electrophilic reactivity, high GSK PFI (>7), high CAD/hERG proxies, phototoxicity, DSC energetics. Actionable counterscreens.
- **Tier 3 (`putative_risk`):** curated reactive metabolites (furan/thiophene/acyl-glucuronide/etc.), moderate aggregation/hERG/CAD proxies, Glaxo/BMS/SureChEMBL/Inpharmatica. Context-dependent; never drop blindly.
- **Tier 4 (`informational_match`):** broad low-specificity SMARTS (`Skin`, `Toxicophore`, `DNABinder`, broad `Genotoxic-Carcinogenicity`, `Reactive-Unstable-Toxic`, non-NMR `Alarm-NMR`, `MLSMR`, `Dundee`, `LINT`, `LD50-Oral`). Audit-only; zero ranking penalty and excluded from actionable counterscreens.

## 5-Axis Composable Policy Model

Instead of rigid monolithic presets, compose five orthogonal axes via CLI flags or a declarative `policy.toml`:
1. **Invariants (always hard):** sanitization, valence, no radicals, allowed elements, stereo-canonical dedup, metal-complex charge conservation, and Bredt bridgehead double-bond checks.
2. **Modality x Route:** `--modality {auto,fragment,small-molecule,covalent,macrocycle,protac,peptide,rlt-chelator}` x `--route {oral,cns,iv,topical,inhaled,chemical-probe}`. Hard gates enforce physical/compartment limits (e.g. `HBD<=3`, `TPSA<=115` for passive CNS); `MW`, `QED`, `PFI`, `CNS MPO`, and `IMHB` stay in ranking and strategy selection.
3. **Six Separated Alert Families** (`hard_reject | soft_penalize | flag_counterscreen | off`): `chemical_instability`, `assay_interference` (filtered by `--assay`), `direct_electrophile` (single-warhead masking via `--allow-warhead`), `bioactivation_genotox` (StrictGenotox vs putative reactive metabolites), `developability_risk`, and `synthesis_cro`.
4. **Stage x Assay:** `--stage {generative-rl,virtual-screen,hts-hit-triage,hit-to-lead,lead-opt}` x `--assay {unknown,biochemical,alphascreen,fluorescence,luciferase,spr,dsf,nmr,cell,xray}`. Use `--exempt-smarts <name_or_smarts>` (e.g. `hydroxamate`, `boronic_acid`, `phthalimide`) to protect intentional target pharmacophores by atom overlap.
5. **Multi-Strategy Ranking & Pareto:** choose `--strategy {balanced,lead-like,complex-oral,cns,synthetic-accessibility,diversity-exploration,portfolio}` or `--pareto` in `funnelkit select`. Use `complex-oral` or `portfolio` when screening mixed or beyond-Ro5/acidic oral chemical space (e.g. statins, sartans, multi-ring inhibitors) so compact QED-heavy fragments do not crowd out complex drug leads.

## Core Commands

```bash
# 1. Environment, ChEMBL RingSystems, stocks, and Kit CLIs
funnelkit doctor --json

# 2. Compare lenient / standard / strict policies on active loss, diversity, and downstream cost
funnelkit compare-policies --mols library.csv --actives actives.csv --standalone --out policy_cmp/ --json

# 3. Synthesize transparent 5-axis policy.toml
funnelkit policy init --modality covalent --route cns --stage lead-opt --assay spr \
  --allow-warhead acrylamide --exempt-smarts boronic_acid --out policy.toml

# 4. Instant single-molecule / file inspection (with 4-tier alert counts)
funnelkit inspect "CC(=O)Oc1ccccc1C(=O)O" --json

# 5. 3-point Batch-0 calibration (actives + atom indices, decoys, structural reference rejection)
funnelkit calibrate --actives actives.csv --decoys decoys.csv --policy policy.toml --out cal/ --json

# 6. Standalone local run (no external inventory or model calls)
funnelkit run --mols library.csv --out run_01/ --policy policy.toml --standalone --json

# 7. Optional only: export -> run external tools separately -> ingest verified evidence
funnelkit export run_01/ --for cofoldkit --af3-json receptor.json --out cf_jobs/ --confidential --json
funnelkit ingest run_01/ --cofoldkit cf_out/ --json
funnelkit export run_01/ --for retrokit --top-n 20 --out rk_jobs/ --json
funnelkit ingest run_01/ --retrokit rk_reports/ --json

# 8. Multi-strategy portfolio or 4-axis Pareto shortlist with MMP pairs
funnelkit select run_01/ --n 24 --strategy portfolio --max-per-scaffold 2 --max-per-cluster 2 --out shortlist/ --json
funnelkit select run_01/ --n 24 --pareto --ood-quota 0.15 --max-per-scaffold 2 --max-per-cluster 2 --out pareto/ --json

# 9. Independent scaffold-split benchmark vs random & QED/SA baselines with shuffle stability
funnelkit benchmark --mols labeled_series.csv --label-col active --n-folds 5 --n-repeats 20 --out bench/ --json
```

## Exit Codes & Safety Contracts
- `0`: full success.
- `2`: partial/degraded result (missing optional oracle, failed CofoldKit engine, or RetroKit silent failure such as empty `round_trip` or all-`unscored` `evidence`).
- `1`: hard input, policy, or environment error.
- Commercial mode blocks AlphaFold 3 in CofoldKit export (`-bop` default) and passes `--commercial-only` to PredictKit `predict-kit`.
- RetroKit export blocks `molab`/`colab`/`kaggle` pools, bypasses peptides to SPPS, and strips commercial RLT chelators to their organic targeting vector.
