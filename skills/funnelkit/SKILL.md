---
name: funnelkit
description: "Run modality-aware molecular filtering, Batch-0 calibration, single-molecule inspection, stock/CRO triage, and diverse shortlist selection via the FunnelKit CLI (built on HEDGEHOG)."
---

# FunnelKit Operational Guide

FunnelKit (`funnelkit` CLI inside `LigandPro/hedgehog`) is the deterministic, agent-ready front end for HEDGEHOG structural filtering, physicochemical triage, stock/CRO checks, and diverse compound selection.

## Quick Command Reference

```bash
# 1. Verify runtime, Lilly backend, stock indexes, and ecosystem tools
funnelkit doctor --json

# 2. List modality and stage presets
funnelkit presets

# 3. Zero-folder instant inspection (SMILES or SDF/CSV)
funnelkit inspect "C=CC(=O)Nc1ccccc1" --allow-warhead acrylamide --json

# 4. Batch-0 calibration on project actives + negative controls BEFORE full filtering
funnelkit calibrate --actives actives.csv --decoys decoys.csv --preset hit-triage --json

# 5. Deterministic full run (no hidden 10k subsampling, exact --out directory)
funnelkit run --mols candidates.csv --out results/triage --preset hit-triage --reference-actives actives.csv --json

# 6. Diverse shortlist with Murcko scaffold and Tanimoto sphere quotas + MMP pairs + SDF export
funnelkit select results/triage --n 24 --max-per-scaffold 2 --max-per-cluster 2 --out results/shortlist --json
```

## Core Contracts

- **Deterministic paths & denominators:** `--out <dir>` writes strictly to `<dir>` (never auto-numbered), processes all rows unless `--sample-size` is explicitly given, and retains empty/invalid SMILES in `molecules.csv` and `manifest.json`.
- **Exit codes:** `0` = full success; `2` = partial success (optional `--crosscheck` oracle degraded cleanly and recorded in `manifest.json`); `1` = input, schema, or infrastructure error.
- **Modality-aware presets:** `hit-triage`, `lead-opt`, `fragment-ro3`, `covalent`, `macrocycle-bro5`, `peptide-rlt`, `cns`, `gen-audit`. Never apply small-molecule Ro5/PAINS/Lilly blind deletions to peptides, macrocycles, RLT chelators, or intentional covalent series.
- **Single-warhead masking:** `--allow-warhead <name|SMARTS>` neutralizes strictly one matched target warhead occurrence during alert evaluation so the intended electrophile passes while any second extraneous electrophile or PAINS core is still caught.
- **OOD 2x2 policy:** `--crosscheck admetforge` never uses conformal-interval-width hard deletion; it reports point prediction, calibrated probability-in-window, and OOD escalation flags.
- **Site config discovery:** `funnelkit.toml` is auto-discovered from `/etc/funnelkit/`, `/mnt/ligandpro/shared_storage/funnelkit/`, `/mnt/ligandpro/funnelkit/`, `~/.config/funnelkit/`, `$FUNNELKIT_CONFIG`, or `--site-config`.
