"""FunnelKit: agent-ready molecular filtering, calibration, and selection CLI built on HEDGEHOG."""

from __future__ import annotations

from importlib import metadata

try:
    __version__ = metadata.version("hedgehog")
except metadata.PackageNotFoundError:
    __version__ = "1.1.46"

__all__ = ["__version__"]
