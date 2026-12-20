"""Shared molecule identity checks for RDKit registries."""

from collections.abc import Iterable
from pathlib import Path

import pandas as pd


def validate_ids(ids: Iterable[str]) -> None:
    seen = set()
    for value in ids:
        if pd.isna(value) or not str(value).strip() or str(value) in seen:
            raise ValueError(
                f"Missing or duplicate mol_idx: {value!r}. Supply unique text IDs."
            )
        seen.add(str(value))


def read_registry(src: Path) -> pd.DataFrame:
    df = (
        pd.read_parquet(src)
        if src.suffix.lower() == ".parquet"
        else pd.read_csv(src, converters={"mol_idx": str})
    )
    validate_ids(df["mol_idx"])
    df["mol_idx"] = df["mol_idx"].astype(str)
    return df
