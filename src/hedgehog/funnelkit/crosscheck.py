"""Thin optional crosscheck adapters for ADMETForge (predict-kit v2), RetroKit, and PoseBusters/CofoldKit."""

from __future__ import annotations

import json
import math
import os
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import pandas as pd
from rdkit import Chem

from hedgehog.funnelkit.medchem_scores import compute_cns_mpo
from hedgehog.funnelkit.settings import FunnelKitSettings

# Compact route/modality-specific endpoint panels & target windows verified against
# ADMETForge predictor-v2 commercial-clean catalog (admetforge-predictor-v2-commercial).
ADMET_PANELS_BY_ROUTE: dict[str, dict[str, tuple[float | None, float | None]]] = {
    "oral": {
        "openadmet_expansionrx__logd": (0.0, 3.5),
        "solprop_aqueous_solubility_298k": (-5.0, None),
        "biogen_hlm_clint": (None, 1.7),  # log10(mL/min/kg) <= 1.7 (~50 mL/min/kg)
        "unitox_cardiotoxicity": (None, 0.5),
        "pharmabench_ames_cc0": (None, 0.5),
    },
    "cns": {
        "openadmet_expansionrx__logd": (1.0, 3.5),
        "b3db_full_bbb_cls": (0.5, None),
        "biogen_mdr1_mdck_er": (None, 0.48),  # log10(ER) <= 0.48 (ER <= 3.0)
        "biogen_hlm_clint": (None, 1.6),  # log10(mL/min/kg) <= 1.6 (~40 mL/min/kg)
        "unitox_cardiotoxicity": (None, 0.5),
    },
    "iv": {
        "solprop_aqueous_solubility_298k": (-4.5, None),
        "unitox_cardiotoxicity": (None, 0.5),
        "pharmabench_ames_cc0": (None, 0.5),
    },
}

# Fallback windows for alternative / legacy / research-nc endpoint IDs when explicitly requested
_ENDPOINT_WINDOW_ALIASES: dict[str, tuple[float | None, float | None]] = {
    "logd_7_4": (0.0, 3.5),
    "logd": (0.0, 3.5),
    "merck_logd_ph_74": (0.0, 3.5),
    "pharmabench_logd_cc0": (0.0, 3.5),
    "openadmet_asap_polaris__logd": (0.0, 3.5),
    "solubility_aqsoldb": (-5.0, None),
    "merck_kinetic_logsaq": (-5.0, None),
    "biogen_solubility_ph68": (1.0, None),
    "clearance_microsome_hlm": (None, 50.0),
    "openadmet_expansionrx__hlm_clint": (None, 1.7),
    "herg": (None, 0.5),
    "cyp3a4_inhibition": (None, 0.5),
    "cyp3a4_veith": (None, 0.5),
    "bbb_martins": (0.5, None),
    "pharmabench_bbb_cc0": (0.5, None),
    "pgp_broccatelli": (None, 0.5),
    "ames": (None, 0.5),
}

_BINARY_ENDPOINT_HINTS: frozenset[str] = frozenset(
    {
        "herg",
        "unitox_cardiotoxicity",
        "pharmabench_ames_cc0",
        "ames",
        "b3db_full_bbb_cls",
        "bbb_martins",
        "pharmabench_bbb_cc0",
        "pgp_broccatelli",
        "cyp3a4_inhibition",
        "cyp3a4_veith",
        "tdc_cyp1a2_veith",
        "tdc_cyp2c19_veith",
    }
)

_HIGH_CONF_TOX_ENDPOINTS: frozenset[str] = frozenset(
    {
        "herg",
        "unitox_cardiotoxicity",
        "pharmabench_ames_cc0",
        "ames",
    }
)


def _is_ood_zone(zone: str | None) -> bool:
    if not zone:
        return False
    z = str(zone).strip().lower()
    if z in {"id", "in-domain", "in_domain", "in domain"}:
        return False
    return "ood" in z or "out" in z or z in {"far", "high", "invalid"}


def _is_in_domain_zone(zone: str | None) -> bool:
    if zone is None:
        return True
    z = str(zone).strip().lower()
    return z in {"", "id", "in-domain", "in_domain", "in domain"}


def classify_ood_2x2(
    *,
    point_prediction: float | None,
    window_low: float | None,
    window_high: float | None,
    prob_in_window: float | None = None,
    ood_distance: float | None = None,
    ood_threshold: float = 0.65,
    ood_zone: str | None = None,
    abstain: bool = False,
    batch_shift_status: str | None = None,
) -> dict[str, Any]:
    """Apply 2x2 calibrated point/probability + OOD policy without impossible interval-width hard gates."""
    if batch_shift_status and str(batch_shift_status).lower() == "shifted":
        return {
            "in_window_point": None,
            "prob_in_window": round(float(prob_in_window), 4)
            if prob_in_window is not None
            else None,
            "ood_flag": True,
            "policy_bucket": "batch_shift_warning",
            "recommendation": "escalate_fast_experimental_screen",
        }
    if abstain or point_prediction is None:
        return {
            "in_window_point": None,
            "prob_in_window": None,
            "ood_flag": True if abstain else None,
            "policy_bucket": "abstain_ood" if abstain else "missing_prediction",
            "recommendation": "measure_experimentally",
        }

    in_low = window_low is None or point_prediction >= window_low
    in_high = window_high is None or point_prediction <= window_high
    in_window = bool(in_low and in_high)
    if ood_zone is not None:
        is_ood = _is_ood_zone(ood_zone)
    else:
        is_ood = bool(ood_distance is not None and ood_distance >= ood_threshold)

    if in_window and not is_ood:
        bucket, rec = "in_domain_in_window", "advance"
    elif in_window and is_ood:
        bucket, rec = "high_ood_in_window", "escalate_fast_experimental_screen"
    elif (not in_window) and is_ood:
        bucket, rec = "high_ood_out_of_window", "uncertain_ood_verify_before_drop"
    else:
        bucket, rec = "in_domain_out_of_window", "deprioritize_in_ranking"

    return {
        "in_window_point": in_window,
        "prob_in_window": round(float(prob_in_window), 4)
        if prob_in_window is not None
        else None,
        "ood_flag": is_ood,
        "policy_bucket": bucket,
        "recommendation": rec,
    }


def estimate_prob_in_window(
    point: float | None,
    interval_low: float | None,
    interval_high: float | None,
    window_low: float | None,
    window_high: float | None,
    confidence: float = 0.90,
    *,
    is_binary: bool = False,
) -> float | None:
    """Estimate calibrated probability-in-window from point prediction and conformal interval (or Bernoulli probability)."""
    if point is None:
        return None
    if is_binary:
        p = max(0.0, min(1.0, float(point)))
        if window_low is not None and window_high is None:
            return round(p, 4)
        if window_low is None and window_high is not None:
            return round(1.0 - p, 4)
        return round(p, 4)
    if (
        interval_low is not None
        and interval_high is not None
        and interval_high > interval_low
    ):
        z = 1.28155 if abs(confidence - 0.80) < 0.05 else 1.64485
        sigma = max(1e-6, (interval_high - interval_low) / (2.0 * z))
    else:
        sigma = 0.5

    def _cdf(x: float) -> float:
        return 0.5 * (1.0 + math.erf((x - point) / (sigma * math.sqrt(2.0))))

    p_high = _cdf(window_high) if window_high is not None else 1.0
    p_low = _cdf(window_low) if window_low is not None else 0.0
    return max(0.0, min(1.0, p_high - p_low))


def _row_mol_id(row: dict[str, Any], fallback_idx: int | None) -> str | None:
    for key in ("row_id", "mol_id", "mol_idx", "id"):
        val = row.get(key)
        if val is not None and str(val).strip() != "":
            return str(val)
    return str(fallback_idx) if fallback_idx is not None else None


def _worst_ood_zone(zones: list[str]) -> str | None:
    if not zones:
        return None
    lows = [(z, z.strip().lower()) for z in zones]
    for z, zl in lows:
        if "severe" in zl or zl == "invalid":
            return z
    for z, zl in lows:
        if "near" in zl or "out" in zl or "ood" in zl:
            return z
    for z, zl in lows:
        if zl == "unknown":
            return z
    return zones[0]


def _parse_predict_kit_rows(
    rows: list[dict[str, Any]],
    windows: dict[str, tuple[float | None, float | None]],
) -> dict[str, dict[str, Any]]:
    """Aggregate per-(molecule, endpoint) predict-kit v2 rows into per-molecule summaries."""
    grouped: dict[str, list[dict[str, Any]]] = {}
    for idx, row in enumerate(rows):
        mol_id = _row_mol_id(row, idx)
        grouped.setdefault(mol_id, []).append(row)

    out: dict[str, dict[str, Any]] = {}
    for mol_id, items in grouped.items():
        probs: list[float] = []
        ood_zones: list[str] = []
        abstain_reasons: list[str] = []
        shift_statuses: list[str] = []
        gates: list[float] = []
        releases: dict[str, str] = {}
        logd_val: float | None = None
        logd_lo: float | None = None
        logd_hi: float | None = None
        logd_zone: str | None = None
        logd_abstain = False
        logd_window: tuple[float | None, float | None] | None = None
        any_abstain = False
        any_in_domain_tox = False

        for r in items:
            ep = str(r.get("endpoint_id") or r.get("endpoint") or "").lower()
            pred = r.get("prediction")
            if pred is None and "calibrated_probability" in r:
                pred = r.get("calibrated_probability")
            if pred is None and "logd74" in r:
                pred = r.get("logd74")
                ep = "openadmet_expansionrx__logd"
            lo90 = r.get("lower_90")
            hi90 = r.get("upper_90")
            abstain = bool(r.get("abstain", False))
            zone = r.get("ood_zone")
            gate = r.get("ood_routing_gate")
            shift = r.get("batch_shift_status")
            task_type = str(r.get("task_type") or "").strip().lower()
            if r.get("release_id") and ep:
                releases[ep] = str(r["release_id"])
            if zone:
                ood_zones.append(str(zone))
            if gate is not None:
                try:
                    gates.append(float(gate))
                except (TypeError, ValueError):
                    pass
            if shift:
                shift_statuses.append(str(shift))
            if abstain:
                any_abstain = True
                if r.get("abstention_reason"):
                    abstain_reasons.append(f"{ep}:{r['abstention_reason']}")

            win = windows.get(ep) or _ENDPOINT_WINDOW_ALIASES.get(ep)
            is_binary = (
                task_type in {"binary_classification", "classification", "binary"}
                or (r.get("calibrated_probability") is not None)
                or (ep in _BINARY_ENDPOINT_HINTS and lo90 is None and hi90 is None)
            )
            if pred is not None and not abstain:
                try:
                    pf = float(
                        r.get("calibrated_probability")
                        if is_binary and r.get("calibrated_probability") is not None
                        else pred
                    )
                except (TypeError, ValueError):
                    pf = None
                if pf is not None:
                    if "logd" in ep:
                        logd_val = pf
                        logd_lo = float(lo90) if lo90 is not None else None
                        logd_hi = float(hi90) if hi90 is not None else None
                        logd_zone = str(zone) if zone else None
                        logd_abstain = abstain
                        logd_window = win
                    if win is not None:
                        p_win = estimate_prob_in_window(
                            pf,
                            float(lo90) if lo90 is not None else None,
                            float(hi90) if hi90 is not None else None,
                            win[0],
                            win[1],
                            confidence=0.90,
                            is_binary=is_binary,
                        )
                        if p_win is not None:
                            probs.append(p_win)
                    if (
                        ep in _HIGH_CONF_TOX_ENDPOINTS
                        and pf >= 0.7
                        and _is_in_domain_zone(zone)
                    ):
                        any_in_domain_tox = True

        mean_prob = round(sum(probs) / len(probs), 4) if probs else None
        shift_flag = (
            "shifted"
            if any(s.lower() == "shifted" for s in shift_statuses)
            else (shift_statuses[0] if shift_statuses else None)
        )
        worst_zone = _worst_ood_zone(ood_zones)
        default_logd_win = (
            logd_window
            or windows.get("openadmet_expansionrx__logd")
            or windows.get("logd_7_4")
            or (0.0, 3.5)
        )
        c2x2 = classify_ood_2x2(
            point_prediction=logd_val if logd_val is not None else mean_prob,
            window_low=default_logd_win[0] if logd_val is not None else 0.5,
            window_high=default_logd_win[1] if logd_val is not None else 1.0,
            prob_in_window=mean_prob,
            ood_zone=worst_zone or logd_zone,
            abstain=logd_abstain or (any_abstain and not probs),
            batch_shift_status=shift_flag,
        )
        out[mol_id] = {
            "admet_ranking_eligible": len(ood_zones) == len(items)
            and _is_in_domain_zone(worst_zone)
            and not any_abstain
            and str(shift_flag).lower() != "shifted",
            "admet_logd74": round(logd_val, 3) if logd_val is not None else None,
            "admet_logd74_lower_90": round(logd_lo, 3) if logd_lo is not None else None,
            "admet_logd74_upper_90": round(logd_hi, 3) if logd_hi is not None else None,
            "admet_prob_in_window": mean_prob,
            "admet_ood_zone": worst_zone,
            "admet_ood_routing_gate": round(min(gates), 4) if gates else None,
            "admet_abstain": any_abstain,
            "admet_abstention_reason": "; ".join(sorted(set(abstain_reasons)))
            if abstain_reasons
            else None,
            "admet_batch_shift_status": shift_flag,
            "admet_high_conf_in_domain_tox": any_in_domain_tox,
            "admet_policy_bucket": c2x2["policy_bucket"],
            "admet_recommendation": c2x2["recommendation"],
            "admet_releases": releases,
        }
    return out


def apply_admetforge_predictions(
    df: pd.DataFrame,
    rows: list[dict[str, Any]],
    *,
    route: str = "oral",
    modality: str = "small-molecule",
    custom_windows: dict[str, tuple[float | None, float | None]] | None = None,
) -> pd.DataFrame:
    """Merge parsed predict-kit v2 rows into a FunnelKit registry DataFrame and refine CNS MPO / PFI."""
    windows = dict(
        custom_windows
        or ADMET_PANELS_BY_ROUTE.get(route, ADMET_PANELS_BY_ROUTE["oral"])
    )
    pred_map = _parse_predict_kit_rows(rows, windows)
    out = df.copy()
    fields = (
        "admet_ranking_eligible",
        "admet_logd74",
        "admet_logd74_lower_90",
        "admet_logd74_upper_90",
        "admet_prob_in_window",
        "admet_ood_zone",
        "admet_ood_routing_gate",
        "admet_abstain",
        "admet_abstention_reason",
        "admet_batch_shift_status",
        "admet_high_conf_in_domain_tox",
        "admet_policy_bucket",
        "admet_recommendation",
    )
    for col in fields:
        out[col] = (
            out["mol_idx"].astype(str).map(lambda k, c=col: pred_map.get(k, {}).get(c))
        )
    out["admet_oral_advisory_only"] = modality in {
        "macrocycle",
        "protac",
        "peptide",
        "rlt-chelator",
    }

    if "admet_logd74" in out.columns and "n_arom_rings" in out.columns:
        for idx, row in out.iterrows():
            ld = row.get("admet_logd74")
            if (
                pd.notna(ld)
                and row.get("admet_ranking_eligible")
                and not row["admet_oral_advisory_only"]
            ):
                ld_f = float(ld)
                if pd.notna(row.get("n_arom_rings")):
                    pfi_val = round(ld_f + float(row["n_arom_rings"]), 3)
                    out.at[idx, "pfi"] = pfi_val
                    if "pfi_risk_tier" in out.columns:
                        out.at[idx, "pfi_risk_tier"] = (
                            "low"
                            if pfi_val < 5.0
                            else ("moderate" if pfi_val <= 7.0 else "high")
                        )
                if all(pd.notna(row.get(k)) for k in ("mw", "clogp", "tpsa", "hbd")):
                    out.at[idx, "cns_mpo"] = compute_cns_mpo(
                        mw=float(row["mw"]),
                        clogp=float(row["clogp"]),
                        tpsa=float(row["tpsa"]),
                        hbd=int(row["hbd"]),
                        logd74=ld_f,
                        est_basic_pka=float(row["est_basic_pka"])
                        if pd.notna(row.get("est_basic_pka"))
                        else None,
                        est_acidic_pka=float(row["est_acidic_pka"])
                        if pd.notna(row.get("est_acidic_pka"))
                        else None,
                        has_carboxylic_acid=bool(row.get("has_carboxylic_acid", False)),
                    )
    return out


def _validate_prediction_rows(
    rows: list[dict[str, Any]], submitted: dict[str, str], endpoints: list[str]
) -> None:
    remaining = {(mid, ep) for mid in submitted for ep in endpoints}
    received = set()
    for row in rows:
        mid = _row_mol_id(row, None)
        if mid is None or mid not in submitted:
            raise ValueError("Unknown or missing prediction ID")
        ep = str(row.get("endpoint_id") or row.get("endpoint") or "")
        if endpoints:
            if (mid, ep) not in remaining:
                raise ValueError("Unexpected or duplicate endpoint for prediction ID")
            remaining.remove((mid, ep))
            if not row.get("abstain") and not any(
                row.get(field) is not None and math.isfinite(float(row[field]))
                for field in ("prediction", "calibrated_probability")
            ):
                raise ValueError("Missing prediction without explicit abstention")
        if row.get("inchikey") or row.get("input_smiles"):
            mol = Chem.MolFromSmiles(submitted[mid])
            if mol is None or (
                row.get("inchikey") and Chem.MolToInchiKey(mol) != row["inchikey"]
            ):
                raise ValueError("Structure mismatch for prediction ID")
            if row.get("input_smiles"):
                echoed = Chem.MolFromSmiles(row["input_smiles"])
                if echoed is None or Chem.MolToSmiles(mol) != Chem.MolToSmiles(echoed):
                    raise ValueError("Input structure mismatch for prediction ID")
        received.add(mid)
    if remaining or received != set(submitted):
        raise ValueError("Incomplete prediction IDs or endpoints")


def run_admetforge_crosscheck(
    df: pd.DataFrame,
    settings: FunnelKitSettings,
    *,
    catalog_dir: Path | None = None,
    route: str = "oral",
    modality: str = "small-molecule",
    commercial_only: bool = True,
    endpoints: list[str] | None = None,
    server_url: str | None = None,
    source: str = "auto",
    max_loaded_models: int = 1,
    timeout_s: int = 300,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Invoke ADMETForge predict-kit v2 on surviving shortlist; soft-degrade cleanly if unavailable."""
    predict_kit_exe = settings.resolve_executable(
        "predicate_kit", "predicate-kit"
    ) or settings.resolve_executable("predict_kit", "predict-kit")
    legacy_exe = settings.resolve_executable("admetforge", "admetforge")
    exe = predict_kit_exe or (legacy_exe if source != "local" else None)
    catalog = settings.resolve_admetforge_catalog(catalog_dir)
    eff_server = server_url or (
        os.environ.get("ADMETFORGE_API_URL") if source != "local" else None
    )
    if not exe:
        return df, {
            "oracle": "admetforge",
            "status": "degraded",
            "reason": "No compatible predictor installed for the requested mode",
        }

    survived = df[df["survived"].astype(bool)] if "survived" in df.columns else df
    if survived.empty:
        return df, {
            "oracle": "admetforge",
            "status": "skipped",
            "reason": "no_surviving_molecules",
        }

    windows = ADMET_PANELS_BY_ROUTE.get(route, ADMET_PANELS_BY_ROUTE["oral"])
    req_endpoints = list(endpoints) if endpoints else list(windows.keys())

    # Strip metallated RLT chelator to free targeting vector to avoid has_rare_element abstention.
    smiles_to_score: list[str] = []
    vector_stripped_count = 0
    for _, row in survived.iterrows():
        smi = str(row.get("smiles_std") or row.get("smiles_raw") or "")
        row_mod = str(row.get("modality") or modality).lower()
        if row_mod in {"rlt_chelator", "rlt-chelator", "organometallic"} and smi:
            from hedgehog.funnelkit.ecosystem import strip_rlt_chelator_to_vector

            stripped, _note = strip_rlt_chelator_to_vector(smi)
            if stripped and stripped != smi:
                smi = stripped
                vector_stripped_count += 1
        smiles_to_score.append(smi)

    with tempfile.TemporaryDirectory(prefix="funnelkit_admet_") as tmpdir:
        in_csv = Path(tmpdir) / "candidates.csv"
        out_json = Path(tmpdir) / "predict_kit_out.json"
        pd.DataFrame(
            {
                "mol_idx": survived["mol_idx"].astype(str).tolist(),
                "smiles": smiles_to_score,
            }
        ).to_csv(in_csv, index=False)

        if predict_kit_exe:
            cmd = [
                predict_kit_exe,
                "run",
                "--input",
                str(in_csv),
                "--smiles-col",
                "smiles",
                "--id-col",
                "mol_idx",
                "--source",
                source,
                "--max-loaded-models",
                str(max(1, max_loaded_models)),
                "--policy",
                "advisory",
                "--format",
                "json",
                "--output",
                str(out_json),
            ]
            if source == "local":
                cmd.append("--offline")
            if commercial_only:
                cmd.append("--commercial-only")
            if catalog:
                cmd.extend(["--catalog", str(catalog)])
            if eff_server:
                cmd.extend(["--server", str(eff_server)])
            for ep in req_endpoints:
                cmd.extend(["--endpoint", ep])
        else:
            if not catalog:
                return df, {
                    "oracle": "admetforge",
                    "status": "degraded",
                    "reason": "Legacy admetforge CLI requires --catalog / ADMETFORGE_CATALOG",
                }
            cmd = [
                str(legacy_exe),
                "panel-predict",
                "--catalog",
                str(catalog),
                "--smiles-file",
                str(in_csv),
                "--output",
                str(out_json),
            ]

        try:
            env = os.environ.copy()
            if source == "local":
                env.pop("ADMETFORGE_API_URL", None)
            proc = subprocess.run(
                cmd, capture_output=True, text=True, timeout=timeout_s, env=env
            )
            if proc.returncode != 0 or not out_json.is_file():
                return df, {
                    "oracle": "admetforge",
                    "status": "degraded",
                    "cli": exe,
                    "reason": (
                        proc.stderr or proc.stdout or f"exit_code={proc.returncode}"
                    ).strip()[-480:],
                }
            raw = json.loads(out_json.read_text(encoding="utf-8"))
            rows = (
                raw
                if isinstance(raw, list)
                else raw.get("predictions", raw.get("rows", []))
            )
            submitted = dict(zip(survived["mol_idx"].astype(str), smiles_to_score))
            _validate_prediction_rows(
                rows, submitted, req_endpoints if predict_kit_exe else []
            )
            out_df = apply_admetforge_predictions(
                df, rows, route=route, modality=modality
            )
            n_ood = int(
                out_df["admet_ood_zone"]
                .map(lambda z: _is_ood_zone(z if pd.notna(z) else None))
                .sum()
            )
            n_abstain = int(out_df["admet_abstain"].fillna(False).astype(bool).sum())
            n_shift = int(
                (
                    out_df["admet_batch_shift_status"].astype(str).str.lower()
                    == "shifted"
                ).sum()
            )
            return out_df, {
                "oracle": "admetforge",
                "status": "ok",
                "cli": exe,
                "mode": "predict-kit-v2" if predict_kit_exe else "legacy-panel-predict",
                "commercial_only": commercial_only,
                "endpoints": req_endpoints,
                "n_scored": len({_row_mol_id(r, i) for i, r in enumerate(rows)}),
                "n_eligible_for_ranking": int(
                    (
                        out_df["admet_ranking_eligible"].eq(True)
                        & ~out_df["admet_oral_advisory_only"]
                    ).sum()
                ),
                "n_out_of_domain": n_ood,
                "n_abstained": n_abstain,
                "n_batch_shifted": n_shift,
                "rlt_vectors_stripped": vector_stripped_count,
            }
        except Exception as exc:
            return df, {
                "oracle": "admetforge",
                "status": "degraded",
                "cli": exe,
                "reason": str(exc)[:300],
            }


def run_retrokit_crosscheck(
    df: pd.DataFrame,
    settings: FunnelKitSettings,
    *,
    timeout_s: int = 300,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Verify RetroKit CLI availability and report Tier-0/1/2 procurement breakdown; soft-degrade cleanly."""
    exe = settings.resolve_executable("retrokit", "retrokit")
    if not exe:
        return df, {
            "oracle": "retrokit",
            "status": "degraded",
            "reason": "RetroKit CLI not found on host PATH or site config",
        }
    try:
        proc = subprocess.run(
            [exe, "--help"], capture_output=True, text=True, timeout=min(30, timeout_s)
        )
        if proc.returncode != 0:
            return df, {
                "oracle": "retrokit",
                "status": "degraded",
                "reason": f"retrokit --help failed (exit={proc.returncode})",
            }
        status_counts = (
            df["procurement_status"].value_counts().to_dict()
            if "procurement_status" in df.columns
            else {}
        )
        return df, {
            "oracle": "retrokit",
            "status": "ok",
            "cli": exe,
            "procurement_breakdown": status_counts,
            "note": "Use funnelkit export --for retrokit for Docker CASP on non-stock finalists, then funnelkit ingest --retrokit.",
        }
    except Exception as exc:
        return df, {
            "oracle": "retrokit",
            "status": "degraded",
            "reason": str(exc)[:300],
        }


def run_posebusters_crosscheck(
    sdf_path: Path | None,
    *,
    receptor_path: Path | None = None,
    reference_inchikey_map: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Audit 3D SDF poses with PoseBusters (dock mode if receptor provided) and verify 27-char InChIKey preservation."""
    if sdf_path is None or not sdf_path.is_file():
        return {
            "oracle": "posebusters",
            "status": "degraded",
            "reason": "No 3D SDF pose file supplied",
        }

    graph_checks: list[dict[str, Any]] = []
    supplier = Chem.SDMolSupplier(str(sdf_path), removeHs=False)
    for idx, mol in enumerate(supplier):
        if mol is None:
            continue
        name = mol.GetProp("_Name") if mol.HasProp("_Name") else f"pose_{idx + 1}"
        try:
            ik27 = Chem.MolToInchiKey(Chem.RemoveHs(mol))
            ik14 = ik27[:14] if ik27 else None
        except Exception:
            ik27, ik14 = None, None
        expected = (reference_inchikey_map or {}).get(name)
        graph_ok = True if (not expected or not ik14) else (ik14 == expected[:14])
        stereo_ok = (
            True
            if (not expected or not ik27 or len(expected) < 27)
            else (ik27 == expected)
        )
        graph_checks.append(
            {
                "mol_idx": name,
                "pose_ik27": ik27,
                "pose_ik14": ik14,
                "graph_preserved": graph_ok,
                "inchikey27_preserved": stereo_ok,
            }
        )

    pb_summary: dict[str, Any] | None = None
    mode = "dock" if (receptor_path is not None and receptor_path.is_file()) else "mol"
    try:
        from posebusters import PoseBusters

        buster = PoseBusters(config=mode)
        if mode == "dock":
            res_df = buster.bust([str(sdf_path)], None, str(receptor_path))
        else:
            res_df = buster.bust([str(sdf_path)])
        bool_cols = [c for c in res_df.columns if res_df[c].dtype == bool]
        all_pass = int(res_df[bool_cols].all(axis=1).sum()) if bool_cols else 0
        pb_summary = {
            "mode": mode,
            "n_poses": int(len(res_df)),
            "n_all_pass": all_pass,
            "pass_rate": round(all_pass / max(1, len(res_df)), 4),
        }
    except Exception as exc:
        return {
            "oracle": "posebusters",
            "status": "degraded",
            "reason": f"PoseBusters unavailable or failed: {str(exc)[:220]}",
            "graph_checks": graph_checks,
        }

    n_graph_fail = sum(1 for g in graph_checks if not g["graph_preserved"])
    n_stereo_fail = sum(1 for g in graph_checks if not g["inchikey27_preserved"])
    return {
        "oracle": "posebusters",
        "status": "ok",
        "posebusters": pb_summary,
        "n_graph_checked": len(graph_checks),
        "n_graph_failures": n_graph_fail,
        "n_inchikey27_failures": n_stereo_fail,
        "graph_checks": graph_checks,
    }
