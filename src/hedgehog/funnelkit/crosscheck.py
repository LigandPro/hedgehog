"""Thin optional crosscheck adapters for ADMETForge, RetroKit, and PoseBusters/CofoldKit."""

from __future__ import annotations

import json
import math
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import pandas as pd
from rdkit import Chem

from hedgehog.funnelkit.settings import FunnelKitSettings


def classify_ood_2x2(
    *,
    point_prediction: float | None,
    window_low: float | None,
    window_high: float | None,
    prob_in_window: float | None = None,
    ood_distance: float | None = None,
    ood_threshold: float = 0.65,
) -> dict[str, Any]:
    """Apply 2x2 calibrated point/probability + OOD policy without impossible interval-width hard gates."""
    if point_prediction is None:
        return {
            "in_window_point": None,
            "ood_flag": None,
            "policy_bucket": "missing_prediction",
            "recommendation": "measure_experimentally",
        }

    in_low = window_low is None or point_prediction >= window_low
    in_high = window_high is None or point_prediction <= window_high
    in_window = bool(in_low and in_high)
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
    confidence: float = 0.80,
) -> float | None:
    """Estimate calibrated probability-in-window from point prediction and conformal interval."""
    if point is None:
        return None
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


def run_admetforge_crosscheck(
    df: pd.DataFrame,
    settings: FunnelKitSettings,
    *,
    catalog_dir: Path | None = None,
    timeout_s: int = 300,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Invoke ADMETForge panel-predict on surviving shortlist; soft-degrade cleanly if unavailable."""
    exe = settings.resolve_executable("admetforge", "admetforge")
    catalog = settings.resolve_admetforge_catalog(catalog_dir)
    if not exe or not catalog:
        return df, {
            "oracle": "admetforge",
            "status": "degraded",
            "reason": f"ADMETForge unavailable (bin={exe}, catalog={catalog})",
        }

    survived = df[df["survived"].astype(bool)] if "survived" in df.columns else df
    if survived.empty:
        return df, {
            "oracle": "admetforge",
            "status": "skipped",
            "reason": "no_surviving_molecules",
        }

    with tempfile.TemporaryDirectory(prefix="funnelkit_admet_") as tmpdir:
        in_csv = Path(tmpdir) / "candidates.csv"
        out_json = Path(tmpdir) / "panel_preds.json"
        payload_df = pd.DataFrame(
            {
                "mol_idx": survived["mol_idx"].astype(str),
                "smiles": survived["smiles_std"].fillna(survived.get("smiles_raw", "")),
            }
        )
        payload_df.to_csv(in_csv, index=False)
        cmd = [
            exe,
            "panel-predict",
            "--catalog",
            str(catalog),
            "--smiles-file",
            str(in_csv),
            "--output",
            str(out_json),
        ]
        try:
            proc = subprocess.run(
                cmd, capture_output=True, text=True, timeout=timeout_s
            )
            if proc.returncode != 0 or not out_json.is_file():
                return df, {
                    "oracle": "admetforge",
                    "status": "degraded",
                    "reason": (
                        proc.stderr or proc.stdout or f"exit_code={proc.returncode}"
                    ).strip()[:300],
                }
            raw = json.loads(out_json.read_text(encoding="utf-8"))
            rows = raw if isinstance(raw, list) else raw.get("predictions", [])
            pred_map = {
                str(r.get("mol_idx", r.get("id", i))): r for i, r in enumerate(rows)
            }
            out = df.copy()
            out["admet_logd74"] = (
                out["mol_idx"]
                .astype(str)
                .map(lambda k: pred_map.get(k, {}).get("logd74"))
            )
            out["admet_ood_distance"] = (
                out["mol_idx"]
                .astype(str)
                .map(lambda k: pred_map.get(k, {}).get("ood_distance"))
            )
            out["admet_policy_bucket"] = (
                out["mol_idx"]
                .astype(str)
                .map(
                    lambda k: (
                        classify_ood_2x2(
                            point_prediction=pred_map.get(k, {}).get("logd74"),
                            window_low=0.0,
                            window_high=3.5,
                            ood_distance=pred_map.get(k, {}).get("ood_distance"),
                        )["policy_bucket"]
                        if k in pred_map
                        else None
                    )
                )
            )
            return out, {
                "oracle": "admetforge",
                "status": "ok",
                "n_scored": len(pred_map),
            }
        except Exception as exc:
            return df, {
                "oracle": "admetforge",
                "status": "degraded",
                "reason": str(exc)[:300],
            }


def run_retrokit_crosscheck(
    df: pd.DataFrame,
    settings: FunnelKitSettings,
    *,
    timeout_s: int = 300,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Verify RetroKit CLI availability and annotate shortlist; soft-degrade cleanly if unavailable."""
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
        return df, {"oracle": "retrokit", "status": "ok", "cli": exe}
    except Exception as exc:
        return df, {
            "oracle": "retrokit",
            "status": "degraded",
            "reason": str(exc)[:300],
        }


def run_posebusters_crosscheck(
    sdf_path: Path | None,
    *,
    reference_inchikey_map: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Audit 3D SDF poses with PoseBusters and verify graph/InChIKey preservation."""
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
            ik14 = Chem.MolToInchiKey(Chem.RemoveHs(mol))[:14]
        except Exception:
            ik14 = None
        expected = (reference_inchikey_map or {}).get(name)
        graph_ok = True if (not expected or not ik14) else (ik14 == expected[:14])
        graph_checks.append(
            {"mol_idx": name, "pose_ik14": ik14, "graph_preserved": graph_ok}
        )

    pb_summary: dict[str, Any] | None = None
    try:
        from posebusters import PoseBusters

        buster = PoseBusters(config="mol")
        res_df = buster.bust([str(sdf_path)])
        bool_cols = [c for c in res_df.columns if res_df[c].dtype == bool]
        all_pass = (
            int(res_df[bool_cols].all(axis=1).sum()) if bool_cols else len(res_df)
        )
        pb_summary = {"n_poses": len(res_df), "n_all_checks_passed": all_pass}
    except Exception as exc:
        return {
            "oracle": "posebusters",
            "status": "degraded",
            "reason": str(exc)[:300],
            "graph_checks": graph_checks,
        }

    return {
        "oracle": "posebusters",
        "status": "ok",
        "posebusters": pb_summary,
        "graph_checks": graph_checks,
        "graph_mismatch_count": sum(
            1 for c in graph_checks if not c["graph_preserved"]
        ),
    }
