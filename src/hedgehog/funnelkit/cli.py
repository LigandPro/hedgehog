"""FunnelKit CLI: 5-axis policy, inspect, 3-point calibrate, run, export/ingest (CofoldKit/RetroKit), and Pareto select."""

from __future__ import annotations

import json
import platform
import sys
from pathlib import Path
from typing import Any

import typer
from rich.console import Console
from rich.table import Table

from hedgehog.funnelkit import __version__
from hedgehog.funnelkit.alerts import (
    ALERT_EVIDENCE_TIERS,
    ALERT_FAMILIES,
    load_common_alerts,
    load_protecting_groups,
    load_reactive_metabolite_rules,
)
from hedgehog.funnelkit.benchmark import run_validation_benchmark
from hedgehog.funnelkit.compare import compare_policies
from hedgehog.funnelkit.ecosystem import (
    export_for_cofoldkit,
    export_for_retrokit,
    ingest_cofoldkit,
    ingest_retrokit,
)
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
from hedgehog.funnelkit.policy import build_policy, load_policy_toml
from hedgehog.funnelkit.presets import get_preset, list_presets
from hedgehog.funnelkit.ring_systems import load_ring_system_frequencies
from hedgehog.funnelkit.selection import SELECTION_STRATEGIES
from hedgehog.funnelkit.settings import load_settings
from hedgehog.funnelkit.stock import StockCatalogIndex

app = typer.Typer(
    name="funnelkit",
    help=(
        "FunnelKit — 5-axis modality-aware molecular filtering, Batch-0 calibration, "
        "stock/CRO triage, optional external adapters, and Pareto selection."
    ),
    add_completion=False,
    no_args_is_help=True,
)
policy_app = typer.Typer(
    name="policy",
    help="Synthesize, inspect, and validate transparent 5-axis filtering policies (policy.toml).",
    add_completion=False,
    no_args_is_help=True,
)
app.add_typer(policy_app, name="policy")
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


@policy_app.command("init")
def policy_init(
    modality: str = typer.Option(
        "small-molecule",
        "--modality",
        help="fragment, small-molecule, covalent, macrocycle, protac, peptide, rlt-chelator.",
    ),
    route: str = typer.Option(
        "oral", "--route", help="oral, cns, iv, topical, inhaled, chemical-probe."
    ),
    stage: str = typer.Option(
        "hts-hit-triage",
        "--stage",
        help="generative-rl, virtual-screen, hts-hit-triage, hit-to-lead, lead-opt.",
    ),
    assay: str = typer.Option(
        "unknown",
        "--assay",
        help="unknown, biochemical, alphascreen, fluorescence, luciferase, spr, dsf, nmr, cell, xray.",
    ),
    commercial_only: bool = typer.Option(
        True,
        "--commercial-only/--no-commercial-only",
        help="Enforce commercial-clean tools and endpoints.",
    ),
    allow_warhead: list[str] | None = typer.Option(
        None,
        "--allow-warhead",
        help="Intentional covalent warhead(s) to mask once (repeatable).",
    ),
    exempt_smarts: list[str] | None = typer.Option(
        None,
        "--exempt-smarts",
        help="Named pharmacophore or SMARTS to protect from alert rejections (repeatable).",
    ),
    out: str | None = typer.Option(
        None,
        "--out",
        "-o",
        help="Optional path to write policy.toml (prints to stdout if omitted).",
    ),
    json_out: bool = typer.Option(
        False, "--json", help="Emit JSON representation instead of TOML."
    ),
) -> None:
    """Synthesize a transparent 5-axis policy.toml with explicit rationales per alert family."""
    try:
        pol = build_policy(
            modality=modality,
            route=route,
            stage=stage,
            assay=assay,
            commercial_only=commercial_only,
            allow_warheads=allow_warhead,
            exempt_smarts=exempt_smarts,
        )
    except Exception as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=EXIT_ERROR) from exc

    toml_text = pol.to_toml()
    if out:
        target = Path(out).expanduser().resolve()
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(toml_text, encoding="utf-8")
        if json_out:
            _print_json({"policy_toml": str(target), "policy": pol.to_dict()})
        else:
            console.print(f"Wrote 5-axis policy to {target}")
        return

    if json_out:
        _print_json(pol.to_dict())
        return
    typer.echo(toml_text)


@policy_app.command("show")
def policy_show(
    policy_file: str = typer.Argument(
        ..., help="Path to a policy.toml file to inspect and validate."
    ),
    json_out: bool = typer.Option(False, "--json", help="Emit JSON representation."),
) -> None:
    """Load, validate, and display a policy.toml file."""
    try:
        pol = load_policy_toml(policy_file)
    except Exception as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=EXIT_ERROR) from exc
    if json_out:
        _print_json(pol.to_dict())
        return
    table = Table(title=f"Policy: {pol.name}", show_header=True)
    table.add_column("Family / Axis", style="bold")
    table.add_column("Mode / Value")
    table.add_column("Rationale")
    table.add_row(
        "Axes",
        f"modality={pol.modality}, route={pol.route}, stage={pol.stage}, assay={pol.assay}",
        pol.selection_reason,
    )
    for fam in ALERT_FAMILIES:
        table.add_row(
            fam, pol.family_modes.get(fam, "off"), pol.family_rationales.get(fam, "")
        )
    console.print(table)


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
    """Check environment health, cross-platform rules, ChEMBL RingSystems, stock indices, and Kit CLIs."""
    settings = load_settings(site_config)
    resolved_stock_dir = settings.resolve_stock_dir(stock_dir)
    buyables_sqlite = settings.resolve_buyables_sqlite()
    stock_index = StockCatalogIndex(
        stock_dir=resolved_stock_dir, buyables_sqlite=buyables_sqlite
    ).load()
    common_rules = load_common_alerts()
    pg_rules = load_protecting_groups()
    rm_rules = load_reactive_metabolite_rules()
    ring_freqs = load_ring_system_frequencies()
    mm_ver, mm_motifs = load_modern_medchem_panel()

    def _pkg_version(name: str) -> str | None:
        from importlib import metadata

        try:
            return metadata.version(name)
        except metadata.PackageNotFoundError:
            return None

    tools_status = {
        "predict-kit": settings.resolve_executable("predict_kit", "predict-kit"),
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
            "alert_families": list(ALERT_FAMILIES),
            "alert_evidence_tiers": list(ALERT_EVIDENCE_TIERS),
            "common_alerts_smarts_count": len(common_rules),
            "protecting_groups_count": len(pg_rules),
            "reactive_metabolites_count": len(rm_rules),
            "chembl_ring_systems_count": len(ring_freqs),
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
    table.add_row(
        "Alert Families",
        f"{len(ALERT_FAMILIES)} separated families ({len(common_rules)} SMARTS + {len(pg_rules)} PG + {len(rm_rules)} RM)",
    )
    table.add_row(
        "ChEMBL RingSystems", f"{len(ring_freqs)} canonical ring systems + Bredt rule"
    )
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
        "PredictKit Catalog",
        str(admet_catalog) if admet_catalog else "not configured",
    )
    for k, v in tools_status.items():
        table.add_row(f"CLI: {k}", v or "not found")
    console.print(table)


@app.command()
def presets(
    show: str | None = typer.Option(
        None, "--show", help="Show full 5-axis policy details for one preset."
    ),
    json_out: bool = typer.Option(False, "--json", help="Emit JSON output."),
) -> None:
    """List available modality- and stage-specific presets (plus auto-selection default)."""
    if show:
        try:
            preset = get_preset(show)
        except KeyError as exc:
            console.print(f"[red]Error:[/red] {exc}")
            raise typer.Exit(code=EXIT_ERROR) from exc
        _print_json(preset.to_dict())
        return

    all_presets = list_presets()
    if json_out:
        _print_json([p.to_dict() for p in all_presets])
        return

    table = Table(title="FunnelKit Presets (default: auto)", show_header=True)
    table.add_column("Preset", style="bold", no_wrap=True)
    table.add_column("Axes (Modality / Route / Stage)")
    table.add_column("Description")
    table.add_row(
        "auto",
        "inferred / oral|iv / hts|vs",
        "Default: auto-selects modality and policy from input molecules; override any axis freely.",
    )
    for p in all_presets:
        table.add_row(p.name, f"{p.modality} / {p.route} / {p.stage}", p.description)
    console.print(table)


@app.command()
def inspect(
    targets: list[str] = typer.Argument(
        ..., help="One or more SMILES strings or molecule file paths."
    ),
    preset: str = typer.Option(
        "auto", "--preset", "-p", help="Preset name or auto (default)."
    ),
    policy: str | None = typer.Option(
        None, "--policy", help="Optional declarative policy.toml file."
    ),
    modality: str | None = typer.Option(
        None, "--modality", help="Explicit modality axis override."
    ),
    route: str | None = typer.Option(
        None,
        "--route",
        help="Explicit route axis (oral, cns, iv, topical, inhaled, chemical-probe).",
    ),
    stage: str | None = typer.Option(
        None,
        "--stage",
        help="Explicit stage axis (generative-rl, virtual-screen, hts-hit-triage, hit-to-lead, lead-opt).",
    ),
    assay: str | None = typer.Option(
        None,
        "--assay",
        help="Assay format (unknown, biochemical, alphascreen, fluorescence, luciferase, spr, dsf, nmr, cell, xray).",
    ),
    allow_warhead: list[str] | None = typer.Option(
        None,
        "--allow-warhead",
        help="Target warhead name or SMARTS to mask once (repeatable).",
    ),
    exempt_smarts: list[str] | None = typer.Option(
        None,
        "--exempt-smarts",
        help="Pharmacophore name or SMARTS to protect from alerts (repeatable).",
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
            policy_path=policy,
            modality=modality,
            route=route,
            stage=stage,
            assay=assay,
            allow_warheads=allow_warhead,
            exempt_smarts=exempt_smarts,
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
        title=f"FunnelKit Inspect (policy={report['preset']}, lilly={report['lilly_backend']})",
        show_header=True,
    )
    table.add_column("ID", style="bold")
    table.add_column("Modality / Ion")
    table.add_column("MW / cLogP / PFI")
    table.add_column("CNS MPO / QED / IMHB")
    table.add_column("Gate / Alerts")
    table.add_column("Stock / CRO")
    for m in report["molecules"]:
        ph = m["physichem"]
        mod = m["modality"]
        st = m["stock"]
        cro = m["cro"]
        tc = m.get("alert_tier_counts") or {}
        t_summary = (
            f"T1={tc.get('specific_violation', 0)} "
            f"T2={tc.get('validated_risk', 0)} "
            f"T3={tc.get('putative_risk', 0)} "
            f"T4={tc.get('informational_match', 0)}"
        )
        gate = "PASS" if m["survived"] else f"FAIL:{m['first_rejection_code']}"
        price_s = (
            f" (${st['min_price_usd_per_g']}/g)"
            if st.get("min_price_usd_per_g")
            else ""
        )
        cro_str = ", ".join(cro["cro_red_flags"]) if cro["cro_red_flags"] else "clean"
        table.add_row(
            str(m["mol_idx"]),
            f"{mod['primary_modality']} / {ph['ionization_class']}",
            f"{ph['mw']} / {ph['clogp']} / {ph['pfi']}",
            f"{ph['cns_mpo']} / {ph['qed']} / {ph['imhb_count']}",
            f"{gate} ({t_summary})",
            f"{st['procurement_status']}{price_s}; {cro_str}",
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
        "auto", "--preset", "-p", help="Preset to audit or auto (default)."
    ),
    policy: str | None = typer.Option(
        None, "--policy", help="Optional declarative policy.toml file."
    ),
    modality: str | None = typer.Option(
        None, "--modality", help="Explicit modality axis override."
    ),
    route: str | None = typer.Option(
        None, "--route", help="Explicit route axis override."
    ),
    stage: str | None = typer.Option(
        None, "--stage", help="Explicit stage axis override."
    ),
    assay: str | None = typer.Option(
        None, "--assay", help="Explicit assay format override."
    ),
    allow_warhead: list[str] | None = typer.Option(
        None, "--allow-warhead", help="Target warhead name or SMARTS to mask once."
    ),
    exempt_smarts: list[str] | None = typer.Option(
        None,
        "--exempt-smarts",
        help="Pharmacophore name or SMARTS to protect from alerts.",
    ),
    lilly_backend: str = typer.Option(
        "auto", "--lilly-backend", help="Lilly backend: auto, native, or rdkit_compat."
    ),
    out: str | None = typer.Option(
        None,
        "--out",
        "-o",
        help="Optional directory to save calibration.json and policy.toml.",
    ),
    site_config: str | None = typer.Option(
        None, "--site-config", help="Optional funnelkit.toml override."
    ),
    json_out: bool = typer.Option(
        False, "--json", help="Emit JSON calibration report."
    ),
) -> None:
    """3-point Batch-0 calibration: active retention, decoy enrichment, reference-panel rejection, and unique_kills_by_rule."""
    try:
        report = calibrate_preset(
            actives,
            decoys_path=decoys,
            preset_name=preset,
            policy_path=policy,
            modality=modality,
            route=route,
            stage=stage,
            assay=assay,
            allow_warheads=allow_warhead,
            exempt_smarts=exempt_smarts,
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
    fda = report["approved_drugs_benchmark"]
    console.print(
        f"[bold]Calibration ({report['preset']}):[/bold] Actives survived {act['survived']}/{act['total']} ({act['survival_rate'] * 100:.1f}%)"
    )
    if fda["survival_rate"] is None:
        console.print("Reference panel: insufficient matching controls.")
    else:
        console.print(
            f"Reference panel ({fda['reference_count']} structures): survival={fda['survival_rate']:.1%}, rejection={fda['overall_fpr']:.1%}"
        )
    if report["decoys"]:
        dec = report["decoys"]
        console.print(
            f"Decoys rejected {dec['rejected']}/{dec['total']} ({dec['rejection_rate'] * 100:.1f}%), enrichment={report['enrichment_ratio']}"
        )
    if act["unique_kills_by_rule"]:
        console.print("Unique kills on actives (single-rule drops):")
        for item in act["unique_kills_by_rule"][:6]:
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
        "auto", "--preset", "-p", help="Filtering preset name or auto (default)."
    ),
    policy: str | None = typer.Option(
        None, "--policy", help="Optional declarative policy.toml file."
    ),
    modality: str | None = typer.Option(
        None, "--modality", help="Explicit modality axis override."
    ),
    route: str | None = typer.Option(
        None,
        "--route",
        help="Route/compartment axis (oral, cns, iv, topical, inhaled, chemical-probe).",
    ),
    stage: str | None = typer.Option(
        None,
        "--stage",
        help="Project stage axis (generative-rl, virtual-screen, hts-hit-triage, hit-to-lead, lead-opt).",
    ),
    assay: str | None = typer.Option(
        None,
        "--assay",
        help="Assay format (unknown, biochemical, alphascreen, fluorescence, luciferase, spr, dsf, nmr, cell, xray).",
    ),
    commercial_only: bool | None = typer.Option(
        None,
        "--commercial-only/--no-commercial-only",
        help="Enforce commercial-clean endpoints and engines.",
    ),
    allow_warhead: list[str] | None = typer.Option(
        None,
        "--allow-warhead",
        help="Target warhead name or SMARTS to mask once (repeatable).",
    ),
    exempt_smarts: list[str] | None = typer.Option(
        None,
        "--exempt-smarts",
        help="Pharmacophore name or SMARTS to protect from alerts (repeatable).",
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
    predict_endpoint: list[str] | None = typer.Option(
        None,
        "--predict-endpoint",
        help="Request one local PredictKit endpoint instead of the route panel. Repeat for multiple endpoints.",
    ),
    crosscheck: str | None = typer.Option(
        None,
        "--crosscheck",
        help="Comma-separated optional oracles: predict-kit (legacy alias: admetforge),retrokit,posebusters.",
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
    standalone: bool = typer.Option(
        False,
        "--standalone",
        help="Ignore site settings, inventories and external tools.",
    ),
    resume: bool = typer.Option(
        False,
        "--resume",
        help="Reuse an intact local result only when inputs, settings and version match.",
    ),
    json_out: bool = typer.Option(
        False, "--json", help="Emit manifest JSON to stdout."
    ),
) -> None:
    """Run the 5-axis FunnelKit pipeline into an exact output directory with unified registry and manifest."""
    checks = (
        [c.strip() for c in crosscheck.split(",") if c.strip()] if crosscheck else []
    )
    try:
        exit_code, manifest = run_funnel(
            mols,
            out,
            preset_name=preset,
            policy_path=policy,
            modality_override=modality,
            route=route,
            stage=stage,
            assay=assay,
            commercial_only=commercial_only,
            allow_warheads=allow_warhead,
            exempt_smarts=exempt_smarts,
            reference_actives_path=reference_actives,
            patent_table_path=patent_table,
            crosschecks=checks,
            predict_endpoints=predict_endpoint,
            pose_sdf_path=pose_sdf,
            sample_size=sample_size,
            lilly_backend=lilly_backend,
            tanimoto_radius=tanimoto_radius,
            stock_dir=stock_dir,
            site_config=site_config,
            overwrite=overwrite,
            resume=resume,
            standalone=standalone,
        )
    except Exception as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=EXIT_ERROR) from exc

    if json_out:
        _print_json(manifest)
    else:
        c = manifest["counts"]
        console.print(
            f"[bold]FunnelKit run complete ({manifest['status']}):[/bold] {c['survived']}/{c['processed_rows']} survived (valid={c['parse_valid']}, policy={manifest['preset']})"
        )
        console.print(f"Policy:   {manifest['policy']['selection_reason']}")
        console.print(f"Manifest: {manifest['artifacts']['manifest_json']}")
        console.print(f"Registry: {manifest['artifacts']['registry_csv']}")
        if manifest["degraded_oracles"]:
            console.print(
                f"[yellow]Degraded optional oracles:[/yellow] {manifest['degraded_oracles']}"
            )
    if exit_code != 0:
        raise typer.Exit(code=exit_code)


@app.command("export")
def export_cmd(
    source: str = typer.Argument(
        ..., help="FunnelKit run directory or molecules.csv/parquet file."
    ),
    target: str = typer.Option(
        ..., "--for", help="Target Kit tool: cofoldkit or retrokit."
    ),
    out: str = typer.Option(
        ..., "--out", "-o", help="Output directory for exported manifests/specs."
    ),
    top_n: int = typer.Option(
        50, "--top-n", "-n", min=1, help="Maximum top surviving molecules to export."
    ),
    protein: str | None = typer.Option(
        None, "--protein", help="[cofoldkit] Receptor FASTA/PDB/CIF path."
    ),
    af3_json: str | None = typer.Option(
        None, "--af3-json", help="[cofoldkit] Receptor AF3 JSON path."
    ),
    ccd: str | None = typer.Option(
        None, "--ccd", help="[cofoldkit] Cofactor/metal CCD codes."
    ),
    models: str | None = typer.Option(
        None,
        "--models",
        help="[cofoldkit] Engine list (default: boltz;openfold3;protenix).",
    ),
    n_models: int = typer.Option(1, "--n-models", help="[cofoldkit] Models per seed."),
    seeds: str = typer.Option("42", "--seeds", help="[cofoldkit] Seed list."),
    commercial_only: bool = typer.Option(
        True,
        "--commercial-only/--no-commercial-only",
        help="[cofoldkit] Block non-commercial AF3.",
    ),
    msa: str = typer.Option(
        "auto", "--msa", help="[cofoldkit] MSA mode (auto, local, none)."
    ),
    confidential: bool = typer.Option(
        False,
        "--confidential",
        help="[cofoldkit] Warn if --msa auto may send sequences externally.",
    ),
    include_in_stock: bool = typer.Option(
        False,
        "--include-in-stock",
        help="[retrokit] Export In-Stock molecules too (default skips them).",
    ),
    engine: str = typer.Option(
        "retrochimera",
        "--engine",
        help="[retrokit] Primary CASP engine (retrochimera or aizynthfinder).",
    ),
    json_out: bool = typer.Option(False, "--json", help="Emit export manifest JSON."),
) -> None:
    """Export filtered FunnelKit shortlist into native CofoldKit or RetroKit job manifests."""
    t_low = target.strip().lower()
    try:
        if t_low == "cofoldkit":
            manifest = export_for_cofoldkit(
                source,
                out,
                protein=protein,
                af3_json=af3_json,
                ccd=ccd,
                models=models,
                n_models=n_models,
                seeds=seeds,
                top_n=top_n,
                commercial_only=commercial_only,
                msa_mode=msa,
                confidential=confidential,
            )
        elif t_low == "retrokit":
            manifest = export_for_retrokit(
                source,
                out,
                top_n=top_n,
                include_in_stock=include_in_stock,
                engine=engine,
            )
        else:
            raise ValueError(
                f"Unsupported --for target {target!r}. Use 'cofoldkit' or 'retrokit'."
            )
    except Exception as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=EXIT_ERROR) from exc

    if json_out:
        _print_json(manifest)
        return
    console.print(
        f"[bold]Exported for {t_low}:[/bold] {json.dumps(manifest, indent=2)}"
    )


@app.command("ingest")
def ingest_cmd(
    source: str = typer.Argument(
        ..., help="FunnelKit run directory or molecules.csv/parquet file to enrich."
    ),
    cofoldkit_dir: str | None = typer.Option(
        None,
        "--cofoldkit",
        help="CofoldKit output directory containing report.json / batch_status.json.",
    ),
    retrokit_path: str | None = typer.Option(
        None, "--retrokit", help="RetroKit retrokit-report-v1 JSON file or directory."
    ),
    posebusters: bool = typer.Option(
        True,
        "--posebusters/--no-posebusters",
        help="Run PoseBusters 3D QC when ingesting CofoldKit structures.",
    ),
    json_out: bool = typer.Option(False, "--json", help="Emit ingest summary JSON."),
) -> None:
    """Ingest CofoldKit 3D reports or RetroKit retrokit-report-v1 outputs back into the FunnelKit registry."""
    if not cofoldkit_dir and not retrokit_path:
        console.print(
            "[red]Error:[/red] Pass --cofoldkit <dir> and/or --retrokit <path>."
        )
        raise typer.Exit(code=EXIT_ERROR)
    results: list[dict[str, Any]] = []
    exit_code = 0
    try:
        if cofoldkit_dir:
            ec, rep = ingest_cofoldkit(
                source, cofoldkit_dir, run_posebusters=posebusters
            )
            results.append(rep)
            exit_code = max(exit_code, ec)
        if retrokit_path:
            ec, rep = ingest_retrokit(source, retrokit_path)
            results.append(rep)
            exit_code = max(exit_code, ec)
    except Exception as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=EXIT_ERROR) from exc

    payload = (
        results[0]
        if len(results) == 1
        else {"exit_code": exit_code, "ingested": results}
    )
    if json_out:
        _print_json(payload)
    else:
        console.print(json.dumps(payload, indent=2))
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
        "composite_score", "--score-col", help="Ranking column name for scalar mode."
    ),
    strategy: str | None = typer.Option(
        None,
        "--strategy",
        help=f"Selection strategy: {', '.join(SELECTION_STRATEGIES)}.",
    ),
    portfolio_weights: str | None = typer.Option(
        None,
        "--portfolio-weights",
        help="Optional comma-separated weights for --strategy portfolio (e.g. balanced=0.35,complex-oral=0.25,diversity-exploration=0.2,synthetic-accessibility=0.2).",
    ),
    pareto: bool = typer.Option(
        False,
        "--pareto",
        help="Use 4-axis Pareto front selection (3D, ADMET, Synthesis, MedChem) with crowding distance.",
    ),
    ood_quota: float = typer.Option(
        0.15,
        "--ood-quota",
        min=0.0,
        max=0.5,
        help="Fraction of Pareto slots reserved for strong-3D/synthesizable OOD chemotypes.",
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
    """Select a diverse top-N shortlist (scalar or 4-axis Pareto front with OOD novelty quota)."""
    parsed_weights: dict[str, float] | None = None
    if portfolio_weights:
        parsed_weights = {}
        for item in portfolio_weights.split(","):
            part = item.strip()
            if not part or "=" not in part:
                continue
            k, v = part.split("=", 1)
            parsed_weights[k.strip()] = float(v.strip())
    try:
        report = select_candidates(
            source,
            n_select=n,
            max_per_scaffold=max_per_scaffold,
            max_per_cluster=max_per_cluster,
            tanimoto_radius=tanimoto_radius,
            score_column=score_col,
            strategy=strategy,
            portfolio_weights=parsed_weights,
            pareto=pareto,
            ood_quota=ood_quota,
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
        f"[bold]Selected ({report['mode']}):[/bold] {report['selected_count']}/{report['requested']} molecules "
        f"({report['distinct_scaffolds']} scaffolds, {report['distinct_tanimoto_clusters']} clusters, "
        f"ood_quota_filled={report['ood_novelty_quota_filled']}, mmp_pairs={report['mmp_pair_count']})"
    )
    if report["artifacts"]["selected_csv"]:
        console.print(f"CSV: {report['artifacts']['selected_csv']}")
    if report["artifacts"]["selected_sdf"]:
        console.print(f"SDF: {report['artifacts']['selected_sdf']}")


@app.command("compare-policies")
def compare_policies_cmd(
    mols: str = typer.Option(
        ..., "--mols", "-m", help="Input molecule library (CSV/TSV/SMI/SDF)."
    ),
    actives: str | None = typer.Option(
        None,
        "--actives",
        "-a",
        help="Optional known actives file to measure active loss per policy.",
    ),
    modality: str = typer.Option(
        "auto", "--modality", help="Modality axis or auto (default)."
    ),
    route: str | None = typer.Option(
        None,
        "--route",
        help="Route axis (oral, cns, iv, topical, inhaled, chemical-probe).",
    ),
    assay: str = typer.Option(
        "unknown",
        "--assay",
        help="Assay format (unknown, biochemical, alphascreen, spr, dsf, nmr, ...).",
    ),
    commercial_only: bool = typer.Option(
        True,
        "--commercial-only/--no-commercial-only",
        help="Enforce commercial-clean mode.",
    ),
    allow_warhead: list[str] | None = typer.Option(
        None, "--allow-warhead", help="Target covalent warhead(s) to mask once."
    ),
    exempt_smarts: list[str] | None = typer.Option(
        None, "--exempt-smarts", help="Pharmacophore name or SMARTS to exempt."
    ),
    custom_policy: str | None = typer.Option(
        None,
        "--custom-policy",
        help="Optional 4th custom policy.toml to compare alongside lenient/standard/strict.",
    ),
    shortlist_n: int = typer.Option(
        100,
        "--shortlist-n",
        min=1,
        help="Shortlist size used to compare shortlist diversity.",
    ),
    sample_size: int | None = typer.Option(
        None, "--sample-size", help="Optional cap on library molecules."
    ),
    lilly_backend: str = typer.Option(
        "auto", "--lilly-backend", help="Lilly backend: auto, native, or rdkit_compat."
    ),
    standalone: bool = typer.Option(
        False, "--standalone", help="Ignore site settings and external stock catalogs."
    ),
    stock_dir: str | None = typer.Option(
        None, "--stock-dir", help="Optional building-block stock directory."
    ),
    site_config: str | None = typer.Option(
        None, "--site-config", help="Optional funnelkit.toml override."
    ),
    out: str | None = typer.Option(
        None,
        "--out",
        "-o",
        help="Optional output directory for comparison JSON, CSV, and policy TOMLs.",
    ),
    json_out: bool = typer.Option(False, "--json", help="Emit JSON comparison report."),
) -> None:
    """Compare lenient, standard, and strict policies on one library (actives loss, diversity, downstream cost)."""
    try:
        report = compare_policies(
            mols,
            actives_path=actives,
            modality=modality,
            route=route,
            assay=assay,
            commercial_only=commercial_only,
            allow_warheads=allow_warhead,
            exempt_smarts=exempt_smarts,
            custom_policy_path=custom_policy,
            shortlist_n=shortlist_n,
            sample_size=sample_size,
            lilly_backend=lilly_backend,
            stock_dir=stock_dir,
            site_config=site_config,
            standalone=standalone,
            out_dir=out,
        )
    except Exception as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=EXIT_ERROR) from exc

    if json_out:
        _print_json(report)
        return

    table = Table(
        title=f"FunnelKit Policy Comparison ({report['context']['modality']} / {report['context']['route']})",
        show_header=True,
    )
    table.add_column("Profile", style="bold")
    table.add_column("Survived")
    table.add_column("Actives Lost")
    table.add_column("Scaffolds / Clusters")
    table.add_column("Cofold GPU-h (est)")
    table.add_column("CASP / Cost (est)")
    for p in report["profiles"]:
        lib = p["library"]
        act = p["actives"]
        div = p["diversity"]
        cost = p["downstream_cost"]
        act_s = (
            f"{act['lost']}/{act['total']} ({act['retention_rate']:.0%} kept)"
            if act
            else "n/a"
        )
        table.add_row(
            p["profile"],
            f"{lib['survived']}/{lib['total']} ({lib['survival_rate']:.1%})",
            act_s,
            f"{div['distinct_scaffolds']} / {div['distinct_tanimoto_clusters']} ({div['scaffold_retention_vs_lenient']:.0%})",
            f"{cost['cofold_gpu_hours_est']}h (-{cost['cofold_gpu_reduction_vs_lenient_pct']:.1f}%)",
            f"{cost['retrokit_casp_jobs']} / ${cost['estimated_procurement_cost_usd']:,.0f}",
        )
    console.print(table)
    for rec in report["recommendations"]:
        console.print(f"  * {rec}")


@app.command("benchmark")
def benchmark_cmd(
    mols: str | None = typer.Option(
        None, "--mols", "-m", help="Labeled CSV/TSV with binary active column."
    ),
    label_col: str | None = typer.Option(
        None, "--label-col", help="Binary label column name (auto-detected if omitted)."
    ),
    actives: str | None = typer.Option(
        None, "--actives", "-a", help="Separate actives file (use with --inactives)."
    ),
    inactives: str | None = typer.Option(
        None,
        "--inactives",
        "-i",
        help="Separate inactives/background file (use with --actives).",
    ),
    preset: str = typer.Option(
        "auto", "--preset", "-p", help="Filtering preset or auto."
    ),
    policy: str | None = typer.Option(
        None, "--policy", help="Optional policy.toml file."
    ),
    modality: str | None = typer.Option(
        None, "--modality", help="Explicit modality override."
    ),
    route: str | None = typer.Option(None, "--route", help="Explicit route override."),
    stage: str | None = typer.Option(None, "--stage", help="Explicit stage override."),
    assay: str | None = typer.Option(None, "--assay", help="Explicit assay override."),
    top_k: int | None = typer.Option(
        None, "--top-k", min=1, help="Top-K shortlist size for EF/Recall."
    ),
    top_fraction: float = typer.Option(
        0.05, "--top-fraction", help="Top fraction if --top-k omitted."
    ),
    max_per_scaffold: int = typer.Option(2, "--max-per-scaffold", min=0),
    max_per_cluster: int = typer.Option(2, "--max-per-cluster", min=0),
    n_folds: int = typer.Option(
        5, "--n-folds", min=2, help="Number of Murcko-scaffold-disjoint folds."
    ),
    n_repeats: int = typer.Option(
        20, "--n-repeats", min=1, help="Input shuffle repeats for stability."
    ),
    seed: int = typer.Option(42, "--seed", help="Random seed."),
    standalone: bool = typer.Option(
        True, "--standalone/--no-standalone", help="Run standalone without site stock."
    ),
    out: str | None = typer.Option(
        None, "--out", "-o", help="Optional output directory."
    ),
    json_out: bool = typer.Option(False, "--json", help="Emit JSON benchmark report."),
) -> None:
    """Run independent validation benchmark (scaffold splits, random & QED/SA baselines, shuffle stability)."""
    try:
        report = run_validation_benchmark(
            mols_path=mols,
            label_col=label_col,
            actives_path=actives,
            inactives_path=inactives,
            preset_name=preset,
            policy_path=policy,
            modality=modality,
            route=route,
            stage=stage,
            assay=assay,
            top_k=top_k,
            top_fraction=top_fraction,
            max_per_scaffold=max_per_scaffold,
            max_per_cluster=max_per_cluster,
            n_folds=n_folds,
            n_repeats=n_repeats,
            seed=seed,
            standalone=standalone,
            out_dir=out,
        )
    except Exception as exc:
        console.print(f"[red]Error:[/red] {exc}")
        raise typer.Exit(code=EXIT_ERROR) from exc

    if json_out:
        _print_json(report)
        return

    ds = report["dataset"]
    fg = report["filter_gate_summary"]
    console.print(
        f"[bold]Benchmark:[/bold] N={ds['total']} (actives={ds['actives']}, inactives={ds['inactives']}, "
        f"top_k={ds['top_k']}, folds={ds['n_scaffold_folds']}, repeats={ds['n_shuffle_repeats']})"
    )
    console.print(
        f"Gate survival: actives={fg['actives_survival_rate']:.1%}, inactives={fg['inactives_survival_rate']:.1%}, "
        f"filter_enrichment={fg['filter_enrichment']}"
    )
    table = Table(title="Method Comparison", show_header=True)
    table.add_column("Method", style="bold")
    table.add_column("EF@K")
    table.add_column("Recall@K")
    table.add_column("Scaf@K")
    table.add_column("AUROC")
    table.add_column("BEDROC20")
    table.add_column("ScafSplit EF")
    table.add_column("Jaccard")
    table.add_column("p vs rand")
    for row in report["methods"]:
        table.add_row(
            row["method"],
            f"{row['ef_at_k_mean']:.2f}±{row['ef_at_k_sd']:.2f}",
            f"{row['recall_at_k_mean']:.3f}",
            f"{row['active_scaffolds_at_k_mean']:.1f}",
            f"{row['auroc']:.3f}" if row["auroc"] is not None else "n/a",
            f"{row['bedroc_20']:.3f}" if row["bedroc_20"] is not None else "n/a",
            f"{row['scaffold_split_ef_mean']:.2f}"
            if row["scaffold_split_ef_mean"] is not None
            else "n/a",
            f"{row['shuffle_jaccard_stability']:.3f}",
            f"{row['p_value_vs_random']:.4f}",
        )
    console.print(table)


def main() -> None:
    app()


if __name__ == "__main__":
    main()
