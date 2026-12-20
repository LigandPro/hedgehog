"""Layered site configuration loader for FunnelKit (mirrors CofoldKit, DesignKit, and GenKit)."""

from __future__ import annotations

import copy
import os
import shutil
import sys
from collections.abc import Mapping
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path
from typing import Any

if sys.version_info >= (3, 11):
    import tomllib
else:
    import tomli as tomllib

ENV_PREFIX = "FUNNELKIT_"
DEFAULT_SITE_CONFIG_PATHS: tuple[Path, ...] = (
    Path("/etc/funnelkit/funnelkit.toml"),
    Path("/mnt/ligandpro/shared_storage/funnelkit/funnelkit.toml"),
    Path("/mnt/ligandpro/funnelkit/funnelkit.toml"),
    Path.home() / ".config" / "funnelkit" / "funnelkit.toml",
)


def _load_packaged_toml(rel_path: str) -> dict[str, Any]:
    root = resources.files("hedgehog.funnelkit")
    data = (root / rel_path).read_bytes()
    return tomllib.loads(data.decode("utf-8"))


def _deep_merge(base: dict[str, Any], override: Mapping[str, Any]) -> dict[str, Any]:
    out = copy.deepcopy(base)
    for key, value in override.items():
        if isinstance(value, Mapping) and isinstance(out.get(key), Mapping):
            out[key] = _deep_merge(out[key], value)
        elif value is not None:
            out[key] = copy.deepcopy(value)
    return out


@dataclass
class FunnelKitSettings:
    """Resolved read-only settings for a FunnelKit invocation."""

    paths: dict[str, Any] = field(default_factory=dict)
    tools: dict[str, Any] = field(default_factory=dict)
    defaults: dict[str, Any] = field(default_factory=dict)
    sources: list[str] = field(default_factory=list)

    def resolve_stock_dir(self, explicit: str | Path | None = None) -> Path | None:
        """Resolve stock directory from explicit flag, env vars, or site config."""
        candidates: list[str | Path | None] = [
            explicit,
            os.environ.get(f"{ENV_PREFIX}STOCK_DIR"),
            os.environ.get("AIZYNTHFINDER_STOCK_DIR"),
            self.paths.get("stock_dir"),
        ]
        for raw in candidates:
            if not raw:
                continue
            path = Path(str(raw)).expanduser()
            if path.exists() and path.is_dir():
                return path.resolve()
        return None

    def resolve_buyables_sqlite(
        self, explicit: str | Path | None = None
    ) -> Path | None:
        """Resolve RetroKit buyables SQLite database if present."""
        candidates: list[str | Path | None] = [
            explicit,
            os.environ.get(f"{ENV_PREFIX}BUYABLES_SQLITE"),
            self.paths.get("buyables_sqlite"),
        ]
        for raw in candidates:
            if not raw:
                continue
            path = Path(str(raw)).expanduser()
            if path.is_file():
                return path.resolve()
        return None

    def resolve_admetforge_catalog(
        self, explicit: str | Path | None = None
    ) -> Path | None:
        """Resolve ADMETForge catalog directory if present."""
        candidates: list[str | Path | None] = [
            explicit,
            os.environ.get(f"{ENV_PREFIX}PREDICATE_KIT_CATALOG"),
            os.environ.get(f"{ENV_PREFIX}PREDICT_KIT_CATALOG"),
            self.paths.get("predict_kit_catalog"),
            os.environ.get(f"{ENV_PREFIX}ADMETFORGE_CATALOG"),
            os.environ.get("ADMETFORGE_CATALOG"),
            self.paths.get("admetforge_catalog"),
        ]
        for raw in candidates:
            if not raw:
                continue
            path = Path(str(raw)).expanduser()
            if path.exists():
                return path.resolve()
        return None

    def resolve_executable(
        self, tool_key: str, default_name: str | None = None
    ) -> str | None:
        """Resolve an external CLI executable via env var, site config, fleet-bin, or PATH."""
        upper = tool_key.upper()
        env_override = os.environ.get(f"{ENV_PREFIX}{upper}_BIN")
        if env_override:
            expanded = Path(env_override).expanduser()
            if expanded.exists():
                return str(expanded)
            found = shutil.which(env_override)
            if found:
                return found

        configured = self.tools.get(f"{tool_key}_bin") or default_name or tool_key
        if configured:
            expanded = Path(str(configured)).expanduser()
            if expanded.is_file():
                return str(expanded)
            found = shutil.which(str(configured))
            if found:
                return found

        fleet_bin_raw = self.paths.get("fleet_bin_dir")
        if fleet_bin_raw and configured:
            candidate = (
                Path(str(fleet_bin_raw)).expanduser() / Path(str(configured)).name
            )
            if candidate.is_file():
                return str(candidate)

        return None


def load_settings(site_config: str | Path | None = None) -> FunnelKitSettings:
    """Load FunnelKit settings with layered site overrides."""
    merged = _load_packaged_toml("data/defaults.toml")
    sources = ["packaged:data/defaults.toml"]

    config_paths: list[Path] = list(DEFAULT_SITE_CONFIG_PATHS)
    env_cfg = os.environ.get(f"{ENV_PREFIX}CONFIG")
    if env_cfg:
        config_paths.append(Path(env_cfg).expanduser())
    if site_config:
        config_paths.append(Path(site_config).expanduser())

    seen: set[Path] = set()
    for path in config_paths:
        try:
            resolved = path.resolve()
        except OSError:
            continue
        if resolved in seen or not resolved.is_file():
            continue
        seen.add(resolved)
        try:
            override = tomllib.loads(resolved.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if isinstance(override, Mapping):
            merged = _deep_merge(merged, override)
            sources.append(str(resolved))

    return FunnelKitSettings(
        paths=dict(merged.get("paths", {})),
        tools=dict(merged.get("tools", {})),
        defaults=dict(merged.get("defaults", {})),
        sources=sources,
    )
