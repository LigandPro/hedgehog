"""FunnelKit CLI: agent-ready molecular filtering, calibration, inspection, and selection."""

from __future__ import annotations

import json
import platform
import sys
from typing import Any

import typer
from rich.console import Console
from rich.table import Table

from hedgehog.funnelkit import __version__
from hedgehog.funnelkit.alerts import load_common_alerts
from hedgehog.funnelkit.engine import (
    EXIT_ERROR,
    calibrate_preset,
    inspect_molecules,
    run_funnel,
    select_candidates,
)
from hedgehog.funnelkit.lilly_compat import (
    native_lilly_supported,
    resolve_lilly_backend,
)
from hedgehog.funnelkit.modern_medchem import load_modern_medchem_panel
from hedgehog.funnelkit.presets import get_preset, list_presets
from hedgehog.funnelkit.settings import load_settings
from hedgehog.funnelkit.stock import StockCatalogIndex

app = typer.Typer(
    name="funnelkit",
    help=(
        "FunnelKit — agent-ready molecular filtering, modality-aware triage, "
        "calibration, and diverse selection built on HEDGEHOG."
    ),
    add_completion=False,
    no_args_is_help=True,
)
console = Console()


def _print_json(payload: Any) -> None:
    typer.echo(json.dumps(payload, indent=2, default=str))


@app.command()
def version(
    json_out: bool = typer.Option(False, "--json", help="Emit JSON output."),
) -> None:
    """Show FunnelKit and HEDGEHOG version information."""
    payload = {"name": "funnelkit", "version": __version__, "core": "hedgehog"}
    if json_out:
        _print_json(payload)
        return
    console.print(f"FunnelKit {__version__} (HEDGEHOG core)")


@app.command()
def doctor(
    site_config: str | None = typer.Option(
        None, "--site-config", help="Optional funnelkit.toml override."
    ),
    stock_dir: str | None = typer.Option(
        None, "--stock-dir", help="Optional building-block stock directory."
    ),
    json_out: bool = typer.Option(
        False, "--json", help="Emit machine-readable JSON report."
    ),
) -> None:
    """Check environment health, cross-platform rules, stock indices, and neighboring Kit CLIs."""
    settings = load_settings(site_config)
    resolved_stock_dir = settings.resolve_stock_dir(stock_dir)
    buyables_sqlite = settings.resolve_buyables_sqlite()
    stock_index = StockCatalogIndex(
        stock_dir=resolved_stock_dir, buyables_sqlite=buyables_sqlite
    ).load()
    common_rules = load_common_alerts()
    mm_ver, mm_motifs = load_modern_medchem_panel()

    def _pkg_version(name: str) -> str | None:
        from importlib import metadata

        try:
            return metadata.version(name)
        except metadata.PackageNotFoundError:
            return None

    tools_status = {
        "admetforge": settings.resolve_executable("admetforge", "admetforge"),
        "retrokit": settings.resolve_executable("retrokit", "retrokit"),
        "cofoldkit": settings.resolve_executable("cofoldkit", "cofoldkit"),
        "burette": settings.resolve_executable("burette", "burette"),
        "gnina": settings.resolve_executable("gnina", "gnina"),
        "smina": settings.resolve_executable("smina", "smina"),
    }
    admet_catalog = settings.resolve_admetforge_catalog()

    payload = {
        "funnelkit_version": __version__,
        "platform": {
            "system": platform.system(),
            "machine": platform.machine(),
            "python": sys.version.split()[0],
        },
        "site_config_sources": settings.sources,
        "packages": {
            "rdkit": _pkg_version("rdkit"),
            "datamol": _pkg_version("datamol"),
            "medchem": _pkg_version("medchem"),
            "prolif": _pkg_version("prolif"),
            "posebusters": _pkg_version("posebusters"),
            "syba": _pkg_version("syba"),
            "pyarrow": _pkg_version("pyarrow"),
        },
        "rules": {
            "common_alerts_smarts_count": len(common_rules),
            "modern_medchem_version": mm_ver,
            "modern_medchem_motifs": len(mm_motifs),
            "native_lilly_supported": native_lilly_supported(),
            "default_lilly_backend": resolve_lilly_backend("auto"),
        },
        "stocks": {
            "stock_dir": str(resolved_stock_dir) if resolved_stock_dir else None,
            "buyables_sqlite": str(buyables_sqlite) if buyables_sqlite else None,
            "sources_loaded": stock_index.sources,
            "metadata": stock_index.metadata,
        },
        "ecosystem": {
            "admetforge_catalog": str(admet_catalog) if admet_catalog else None,
            "executables": tools_status,
        },
    }
    if json_out:
        _print_json(payload)
        return

    table = Table(title=f"FunnelKit Doctor ({__version__})", show_header=True)
    table.add_column("Component", style="bold")
    table.add_column("Status")
    table.add_row(
        "Platform",
        f"{platform.system()} {platform.machine()} / Python {sys.version.split()[0]}",
    )
    table.add_row("Common Alerts", f"{len(common_rules)} compiled SMARTS rules")
    table.add_row("Modern MedChem", f"{mm_ver} ({len(mm_motifs)} motifs)")
    table.add_row(
        "Lilly Backend",
        f"{payload['rules']['default_lilly_backend']} (native={native_lilly_supported()})",
    )
    table.add_row(
        "Stock Sources",
        ", ".join(stock_index.sources)
        if stock_index.sources
        else "none (pass --stock-dir or FUNNELKIT_STOCK_DIR)",
    )
    table.add_row(
        "ADMETForge Catalog", str(admet_catalog) if admet_catalog else "not configured"
    )
    for k, v in tools_status.items():
        table.add_row(f"CLI: {k}", v or "not found")
    console.print(table)


@app.command()
def presets(
    show: str | None = typer.Option(
        None, "--show", help="Show full details for one preset."
    ),
    json_out: bool = typer.Option(False, "--json", help="Emit JSON output."),
) -> None:
    """List available modality- and stage-specific filtering presets."""
    if show:
        try:
            preset = get_preset(show)
        except KeyError as exc:
            console.print(f"[red]Error:[/red] {exc}")
            raise typer.Exit(code=EXIT_ERROR) from exc
        if json_out:
            _print_json(preset.to_dict())
            return
        _print_json(preset.to_dict())
        return

    all_presets = list_presets()
    if json_out:
        _print_json([p.to_dict() for p in all_presets])
        return

    table = Table(title="FunnelKit Presets", show_header=True)
    table.add_column("Preset", style="bold", no_wrap=True)
    table.add_column("Modalities")
    table.add_column("Description")
    for p in all_presets:
        table.add_row(p.name, ", ".join(p.target_modalities), p.description)
    console.print(table)


@app.command()
def inspect(
    targets: list[str] = typer.Argument(
        ..., help="One or more SMILES strings or molecule file paths."
    ),
    preset: str = typer.Option(
        "hit-triage", "--preset", "-p", help="Preset policy for inspection."
    ),
    allow_warhead: list[str] | None = typer.Option(
        None,
        "--allow-warhead",
        help="Target warhead name or SMARTS to mask once (repeatable).",
    ),
    lilly_backend: str = typer.Option(
        "auto", "--lilly-backend", help="Lilly backend: auto, native, or rdkit_compat."
    ),
    stock_dir: str | None = typer.Option(
        None, "--stock-dir", help="Optional stock directory for InChIKey triage."
    ),
    site_config: str | None = typer.Option(
        None, "--site-config", help="Optional funnelkit.toml override."
    ),
    json_out: bool = typer.Option(
        False, "--json", help="Emit full machine-readable JSON output."
    ),
) -> None:
    """Instantly inspect one or more SMILES/files without creating output folders."""
    try:
        settings = load_settings(site_config)
        report = inspect_molecules(
            targets,
            preset_name=preset,
            allow_warheads=allow_warhead,
            lilly_backend=lilly_backend,
            settings=settings,
            stock_dir=stock_dir,
        )
    except Exception as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=EXIT_ERROR) from exc

    if json_out:
        _print_json(report)
        return

    table = Table(
        title=f"FunnelKit Inspect (preset={preset}, lilly={report['lilly_backend']})",
        show_header=True,
    )
    table.add_column("ID", style="bold")
    table.add_column("Modality")
    table.add_column("MW / cLogP / TPSA")
    table.add_column("CNS MPO / QED / SA")
    table.add_column("Alerts (Raw->Eff)")
    table.add_column("Stock / CRO Flags")
    for m in report["molecules"]:
        ph = m["physichem"]
        mod = m["modality"]
        al = m["alerts"]
        st = m["stock"]
        cro = m["cro"]
        raw_c = al["raw"]["total_common_alert_hits"] if al["raw"] else 0
        eff_c = al["effective"]["total_common_alert_hits"] if al["effective"] else 0
        lilly_d = al["effective"]["lilly_demerit"] if al["effective"] else None
        stock_str = (
            "exact"
            if st["in_stock_exact"]
            else ("core" if st["in_stock_core"] else "no")
        )
        cro_str = ", ".join(cro["cro_red_flags"]) if cro["cro_red_flags"] else "clean"
        table.add_row(
            str(m["mol_idx"]),
            f"{mod['primary_modality']} (q={mod['formal_charge']})",
            f"{ph['mw']} / {ph['clogp']} / {ph['tpsa']}",
            f"{ph['cns_mpo']} / {ph['qed']} / {ph['sa_score']}",
            f"{raw_c}->{eff_c} (Lilly={lilly_d})",
            f"stock={stock_str}; {cro_str}",
        )
    console.print(table)


@app.command()
def calibrate(
    actives: str = typer.Option(
        ..., "--actives", "-a", help="Known active compounds (CSV/TSV/SMI/SDF)."
    ),
    decoys: str | None = typer.Option(
        None, "--decoys", "-d", help="Optional negative controls or background set."
    ),
    preset: str = typer.Option(
        "hit-triage", "--preset", "-p", help="Preset to audit against controls."
    ),
    allow_warhead: list[str] | None = typer.Option(
        None, "--allow-warhead", help="Target warhead name or SMARTS to mask once."
    ),
    lilly_backend: str = typer.Option(
        "auto", "--lilly-backend", help="Lilly backend: auto, native, or rdkit_compat."
    ),
    out: str | None = typer.Option(
        None, "--out", "-o", help="Optional directory to save calibration.json."
    ),
    site_config: str | None = typer.Option(
        None, "--site-config", help="Optional funnelkit.toml override."
    ),
    json_out: bool = typer.Option(
        False, "--json", help="Emit JSON calibration report."
    ),
) -> None:
    """Batch-0 calibration: verify active retention, decoy rejection, and rules cutting your series."""
    try:
        report = calibrate_preset(
            actives,
            decoys_path=decoys,
            preset_name=preset,
            allow_warheads=allow_warhead,
            lilly_backend=lilly_backend,
            out_dir=out,
            site_config=site_config,
        )
    except Exception as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=EXIT_ERROR) from exc

    if json_out:
        _print_json(report)
        return

    act = report["actives"]
    console.print(
        f"[bold]Calibration ({preset}):[/bold] Actives survived {act['survived']}/{act['total']} ({act['survival_rate'] * 100:.1f}%)"
    )
    if report["decoys"]:
        dec = report["decoys"]
        console.print(
            f"Decoys rejected {dec['rejected']}/{dec['total']} ({dec['rejection_rate'] * 100:.1f}%), enrichment={report['enrichment_ratio']}"
        )
    if act["rules_cutting_set"]:
        console.print("Top rules cutting actives:")
        for item in act["rules_cutting_set"][:8]:
            console.print(f"  - {item['rule']}: {item['count']}")
    if report["recommendations"]:
        console.print("Recommendations:")
        for rec in report["recommendations"]:
            console.print(f"  * {rec}")


@app.command()
def run(
    mols: str = typer.Option(
        ..., "--mols", "-m", help="Input molecule file (CSV/TSV/SMI/SDF)."
    ),
    out: str = typer.Option(
        ...,
        "--out",
        "-o",
        help="Deterministic output directory (exact path, no auto-numbering).",
    ),
    preset: str = typer.Option(
        "hit-triage", "--preset", "-p", help="Filtering preset name."
    ),
    modality: str | None = typer.Option(
        None, "--modality", help="Explicit modality label override."
    ),
    allow_warhead: list[str] | None = typer.Option(
        None,
        "--allow-warhead",
        help="Target warhead name or SMARTS to mask once (repeatable).",
    ),
    reference_actives: str | None = typer.Option(
        None,
        "--reference-actives",
        help="Known actives file to expand descriptor bounds and compute novelty.",
    ),
    patent_table: str | None = typer.Option(
        None,
        "--patent-table",
        help="Optional patent compounds file for nearest-neighbor similarity.",
    ),
    crosscheck: str | None = typer.Option(
        None,
        "--crosscheck",
        help="Comma-separated optional oracles: admetforge,retrokit,posebusters.",
    ),
    pose_sdf: str | None = typer.Option(
        None, "--pose-sdf", help="Optional 3D SDF pose file for PoseBusters crosscheck."
    ),
    sample_size: int | None = typer.Option(
        None,
        "--sample-size",
        help="Optional explicit cap (default: process all molecules).",
    ),
    lilly_backend: str = typer.Option(
        "auto", "--lilly-backend", help="Lilly backend: auto, native, or rdkit_compat."
    ),
    tanimoto_radius: float = typer.Option(
        0.35,
        "--tanimoto-radius",
        help="Tanimoto distance radius for sphere clustering.",
    ),
    stock_dir: str | None = typer.Option(
        None, "--stock-dir", help="Optional building-block stock directory."
    ),
    site_config: str | None = typer.Option(
        None, "--site-config", help="Optional funnelkit.toml override."
    ),
    overwrite: bool = typer.Option(
        False, "--overwrite", help="Allow overwriting a non-empty output directory."
    ),
    resume: bool = typer.Option(
        False,
        "--resume",
        help="Return existing completed run if manifest and registry already exist.",
    ),
    json_out: bool = typer.Option(
        False, "--json", help="Emit manifest JSON to stdout."
    ),
) -> None:
    """Run the FunnelKit pipeline into an exact output directory with unified registry and manifest."""
    checks = (
        [c.strip() for c in crosscheck.split(",") if c.strip()] if crosscheck else []
    )
    try:
        exit_code, manifest = run_funnel(
            mols,
            out,
            preset_name=preset,
            modality_override=modality,
            allow_warheads=allow_warhead,
            reference_actives_path=reference_actives,
            patent_table_path=patent_table,
            crosschecks=checks,
            pose_sdf_path=pose_sdf,
            sample_size=sample_size,
            lilly_backend=lilly_backend,
            tanimoto_radius=tanimoto_radius,
            stock_dir=stock_dir,
            site_config=site_config,
            overwrite=overwrite,
            resume=resume,
        )
    except Exception as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=EXIT_ERROR) from exc

    if json_out:
        _print_json(manifest)
    else:
        c = manifest["counts"]
        console.print(
            f"[bold]FunnelKit run complete ({manifest['status']}):[/bold] {c['survived']}/{c['processed_rows']} survived (valid={c['parse_valid']}, preset={preset})"
        )
        console.print(f"Manifest: {manifest['artifacts']['manifest_json']}")
        console.print(f"Registry: {manifest['artifacts']['registry_csv']}")
        if manifest["degraded_oracles"]:
            console.print(
                f"[yellow]Degraded optional oracles:[/yellow] {manifest['degraded_oracles']}"
            )
    if exit_code != 0:
        raise typer.Exit(code=exit_code)


@app.command()
def select(
    source: str = typer.Argument(
        ..., help="FunnelKit run directory or molecules.csv/parquet file."
    ),
    n: int = typer.Option(
        24, "--n", "-n", min=1, help="Number of molecules to select."
    ),
    max_per_scaffold: int = typer.Option(
        2,
        "--max-per-scaffold",
        min=0,
        help="Maximum compounds per Murcko scaffold (0 = unlimited).",
    ),
    max_per_cluster: int = typer.Option(
        2,
        "--max-per-cluster",
        min=0,
        help="Maximum compounds per Tanimoto sphere cluster (0 = unlimited).",
    ),
    tanimoto_radius: float = typer.Option(
        0.35,
        "--tanimoto-radius",
        help="Tanimoto distance radius if clustering is recomputed.",
    ),
    score_col: str = typer.Option(
        "composite_score", "--score-col", help="Ranking column name."
    ),
    mmp: bool = typer.Option(
        True,
        "--mmp/--no-mmp",
        help="Identify single-cut MMP pairs among selected leads.",
    ),
    out: str | None = typer.Option(
        None,
        "--out",
        "-o",
        help="Optional output directory for selected.csv, selected.sdf, and mmp_pairs.json.",
    ),
    sdf: str | None = typer.Option(
        None, "--sdf", help="Optional explicit SDF export path for 3D / Burette review."
    ),
    json_out: bool = typer.Option(False, "--json", help="Emit JSON selection summary."),
) -> None:
    """Select a diverse top-N shortlist with Murcko scaffold and Tanimoto cluster quotas."""
    try:
        report = select_candidates(
            source,
            n_select=n,
            max_per_scaffold=max_per_scaffold,
            max_per_cluster=max_per_cluster,
            tanimoto_radius=tanimoto_radius,
            score_column=score_col,
            compute_mmp=mmp,
            out_dir=out,
            sdf_path=sdf,
        )
    except Exception as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=EXIT_ERROR) from exc

    if json_out:
        _print_json(report)
        return

    console.print(
        f"[bold]Selected {report['selected_count']}/{n} candidates[/bold] "
        f"across {report['distinct_scaffolds']} Murcko scaffolds and "
        f"{report['distinct_tanimoto_clusters']} Tanimoto clusters "
        f"(MMP pairs: {report['mmp_pair_count']})."
    )
    if report["artifacts"]["selected_csv"]:
        console.print(f"CSV: {report['artifacts']['selected_csv']}")
    if report["artifacts"]["selected_sdf"]:
        console.print(f"SDF: {report['artifacts']['selected_sdf']}")


if __name__ == "__main__":
    app()
