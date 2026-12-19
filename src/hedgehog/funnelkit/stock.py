"""Fast InChIKey and Murcko-core stock triage against BLDpharm and public vendor catalogues."""

from __future__ import annotations

import csv
import json
import sqlite3
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

_STOCK_TAUT_ENUM = rdMolStandardize.TautomerEnumerator()
_STOCK_TAUT_ENUM.SetMaxTautomers(16)


def compute_inchikeys(
    mol: Chem.Mol | None,
) -> tuple[str | None, str | None, str | None, str | None]:
    """Return (inchikey_27, inchikey_14, murcko_smiles, murcko_inchikey_14)."""
    if mol is None:
        return None, None, None, None
    try:
        ik = Chem.MolToInchiKey(mol)
        ik14 = ik[:14] if ik else None
    except Exception:
        ik, ik14 = None, None

    murcko_smi: str | None = None
    murcko_ik14: str | None = None
    try:
        scaf = MurckoScaffold.GetScaffoldForMol(mol)
        if scaf is not None and scaf.GetNumHeavyAtoms() > 0:
            murcko_smi = Chem.MolToSmiles(scaf, isomericSmiles=False, canonical=True)
            scaf_ik = Chem.MolToInchiKey(scaf)
            murcko_ik14 = scaf_ik[:14] if scaf_ik else None
    except Exception:
        pass
    return ik, ik14, murcko_smi, murcko_ik14


def classify_procurement_status(
    *,
    modality: str | None,
    in_stock_exact: bool,
    in_stock_core: bool,
) -> str:
    """Classify procurement path: In-Stock, Core-in-Stock, SPPS / Conjugation, or Custom CASP."""
    mod = (modality or "").strip().lower()
    if in_stock_exact:
        return "In-Stock"
    if mod in {"peptide", "rlt_chelator", "rlt-chelator", "organometallic"}:
        return "SPPS / Conjugation"
    if in_stock_core:
        return "Core-in-Stock"
    return "Custom CASP"


@dataclass
class StockCatalogIndex:
    """Indexed stock lookup supporting SQLite catalogues and CSV stock directories."""

    stock_dir: Path | None = None
    buyables_sqlite: Path | None = None
    metadata: dict[str, Any] = field(default_factory=dict)
    _sqlite_paths: dict[str, Path] = field(default_factory=dict, repr=False)
    _mem_sets: dict[str, tuple[set[str], set[str]]] = field(
        default_factory=dict, repr=False
    )
    _available_sources: list[str] = field(default_factory=list, repr=False)

    @property
    def available(self) -> bool:
        return bool(self._available_sources or self.buyables_sqlite)

    @property
    def sources(self) -> list[str]:
        out = list(self._available_sources)
        if self.buyables_sqlite and "buyables_sqlite" not in out:
            out.append("buyables_sqlite")
        return out

    def load(self) -> StockCatalogIndex:
        if self.stock_dir and self.stock_dir.is_dir():
            meta_path = self.stock_dir / "stocks.json"
            if meta_path.is_file():
                try:
                    self.metadata = json.loads(meta_path.read_text(encoding="utf-8"))
                except (OSError, ValueError):
                    self.metadata = {}

            for csv_file in sorted(self.stock_dir.glob("*.csv")):
                key = csv_file.stem
                idx_path = self._resolve_or_use_sqlite_cache(csv_file)
                if idx_path is not None:
                    self._sqlite_paths[key] = idx_path
                    self._available_sources.append(key)
                elif csv_file.stat().st_size <= 25 * 1024 * 1024:
                    full_set, block_set = self._load_csv_into_memory(csv_file)
                    self._mem_sets[key] = (full_set, block_set)
                    self._available_sources.append(key)
                else:
                    built = self._build_sqlite_cache(csv_file)
                    if built is not None:
                        self._sqlite_paths[key] = built
                        self._available_sources.append(key)
        return self

    @staticmethod
    def _cache_dir() -> Path:
        d = Path.home() / ".cache" / "funnelkit" / "stock_indexes"
        d.mkdir(parents=True, exist_ok=True)
        return d

    def _sqlite_cache_path(self, csv_file: Path) -> Path:
        stat = csv_file.stat()
        return (
            self._cache_dir()
            / f"{csv_file.stem}_{stat.st_size}_{int(stat.st_mtime)}.sqlite"
        )

    def _resolve_or_use_sqlite_cache(self, csv_file: Path) -> Path | None:
        sibling = csv_file.with_suffix(".sqlite")
        if sibling.is_file():
            return sibling
        cached = self._sqlite_cache_path(csv_file)
        if cached.is_file():
            return cached
        return None

    @staticmethod
    def _load_csv_into_memory(csv_file: Path) -> tuple[set[str], set[str]]:
        full_set: set[str] = set()
        block_set: set[str] = set()
        with csv_file.open(encoding="utf-8", errors="ignore", newline="") as handle:
            reader = csv.reader(handle)
            header = next(reader, None)
            col_idx = 0
            if header:
                lower = [h.strip().lower() for h in header]
                if "inchi_key" in lower:
                    col_idx = lower.index("inchi_key")
                elif "inchikey" in lower:
                    col_idx = lower.index("inchikey")
                elif len(header[0].strip()) >= 14 and "-" in header[0]:
                    val = header[0].strip()
                    full_set.add(val)
                    block_set.add(val[:14])
            for row in reader:
                if col_idx >= len(row):
                    continue
                val = row[col_idx].strip()
                if len(val) >= 14:
                    full_set.add(val)
                    block_set.add(val[:14])
        return full_set, block_set

    def _build_sqlite_cache(self, csv_file: Path) -> Path | None:
        target = self._sqlite_cache_path(csv_file)
        tmp = target.with_suffix(".sqlite.tmp")
        try:
            conn = sqlite3.connect(str(tmp))
            conn.execute("PRAGMA synchronous = OFF")
            conn.execute("PRAGMA journal_mode = MEMORY")
            conn.execute(
                "CREATE TABLE stock_keys (ik TEXT NOT NULL, ik14 TEXT NOT NULL)"
            )
            batch: list[tuple[str, str]] = []
            with csv_file.open(encoding="utf-8", errors="ignore", newline="") as handle:
                reader = csv.reader(handle)
                header = next(reader, None)
                col_idx = 0
                if header:
                    lower = [h.strip().lower() for h in header]
                    if "inchi_key" in lower:
                        col_idx = lower.index("inchi_key")
                    elif "inchikey" in lower:
                        col_idx = lower.index("inchikey")
                for row in reader:
                    if col_idx >= len(row):
                        continue
                    val = row[col_idx].strip()
                    if len(val) >= 14:
                        batch.append((val, val[:14]))
                    if len(batch) >= 50000:
                        conn.executemany(
                            "INSERT INTO stock_keys (ik, ik14) VALUES (?, ?)", batch
                        )
                        batch.clear()
                if batch:
                    conn.executemany(
                        "INSERT INTO stock_keys (ik, ik14) VALUES (?, ?)", batch
                    )
            conn.execute("CREATE INDEX idx_ik ON stock_keys(ik)")
            conn.execute("CREATE INDEX idx_ik14 ON stock_keys(ik14)")
            conn.commit()
            conn.close()
            tmp.replace(target)
            return target
        except Exception:
            if tmp.exists():
                tmp.unlink(missing_ok=True)
            return None

    def lookup_batch(
        self,
        records: list[tuple[str | None, str | None, str | None]],
    ) -> list[dict[str, Any]]:
        """Batch lookup for (inchikey_27, inchikey_14, murcko_inchikey_14) triples."""
        results = [
            {
                "in_stock_exact": False,
                "in_stock_connectivity": False,
                "in_stock_core": False,
                "stock_sources": [],
                "core_stock_sources": [],
            }
            for _ in records
        ]
        if not self.available or not records:
            return results

        all_ik = {r[0] for r in records if r[0]}
        all_ik14 = {r[1] for r in records if r[1]}
        all_core14 = {r[2] for r in records if r[2]}
        query_ik14 = all_ik14 | all_core14

        for source_name, (full_set, block_set) in self._mem_sets.items():
            for idx, (ik, ik14, core14) in enumerate(records):
                if ik and ik in full_set:
                    results[idx]["in_stock_exact"] = True
                    results[idx]["in_stock_connectivity"] = True
                    results[idx]["stock_sources"].append(source_name)
                elif ik14 and ik14 in block_set:
                    results[idx]["in_stock_connectivity"] = True
                    results[idx]["stock_sources"].append(source_name)
                if core14 and core14 in block_set:
                    results[idx]["in_stock_core"] = True
                    results[idx]["core_stock_sources"].append(source_name)

        for source_name, db_path in self._sqlite_paths.items():
            found_ik = self._sqlite_query_set(db_path, "ik", all_ik)
            found_ik14 = self._sqlite_query_set(db_path, "ik14", query_ik14)
            for idx, (ik, ik14, core14) in enumerate(records):
                if ik and ik in found_ik:
                    results[idx]["in_stock_exact"] = True
                    results[idx]["in_stock_connectivity"] = True
                    results[idx]["stock_sources"].append(source_name)
                elif ik14 and ik14 in found_ik14:
                    results[idx]["in_stock_connectivity"] = True
                    results[idx]["stock_sources"].append(source_name)
                if core14 and core14 in found_ik14:
                    results[idx]["in_stock_core"] = True
                    results[idx]["core_stock_sources"].append(source_name)

        return results

    def lookup_prices(
        self,
        canonical_isomeric_smiles: list[str | None],
    ) -> list[dict[str, Any]]:
        """Query exact isomeric SMILES USD/g offers from RetroKit catalogue.sqlite (6 public catalogues)."""
        has_db = bool(self.buyables_sqlite and self.buyables_sqlite.is_file())
        coverage_note = "public_catalogues_only_not_bldpharm" if has_db else None
        results = [
            {
                "min_price_usd_per_g": None,
                "best_supplier": None,
                "offer_count": 0,
                "price_sources": [],
                "price_coverage_note": coverage_note,
            }
            for _ in canonical_isomeric_smiles
        ]
        if not has_db or not canonical_isomeric_smiles:
            return results

        taut_by_idx: dict[int, list[str]] = {}
        all_query_smiles: set[str] = set()
        with rdBase.BlockLogs():
            for idx, smi in enumerate(canonical_isomeric_smiles):
                if not smi:
                    continue
                cands = [smi]
                all_query_smiles.add(smi)
                m = Chem.MolFromSmiles(smi)
                if m is not None:
                    try:
                        canon_t = _STOCK_TAUT_ENUM.Canonicalize(m)
                        tsmi = Chem.MolToSmiles(
                            canon_t, canonical=True, isomericSmiles=True
                        )
                        if tsmi and tsmi != smi:
                            cands.append(tsmi)
                            all_query_smiles.add(tsmi)
                    except Exception:
                        pass
                taut_by_idx[idx] = cands

        unique_smiles = sorted(all_query_smiles)
        if not unique_smiles:
            return results

        offers_by_smiles: dict[str, list[tuple[float | None, str, str]]] = {}
        conn = sqlite3.connect(str(self.buyables_sqlite))
        try:
            cur = conn.cursor()
            tables = {
                r[0]
                for r in cur.execute(
                    "SELECT name FROM sqlite_master WHERE type='table'"
                ).fetchall()
            }
            if "offers" not in tables:
                return results
            chunk = 800
            for i in range(0, len(unique_smiles), chunk):
                part = unique_smiles[i : i + chunk]
                placeholders = ",".join("?" for _ in part)
                for smi, src, raw_data in cur.execute(
                    f"SELECT smiles, source, data FROM offers WHERE smiles IN ({placeholders})",
                    part,
                ):
                    try:
                        payload = json.loads(raw_data) if raw_data else {}
                    except ValueError:
                        payload = {}
                    raw_price = payload.get("price_per_gram_usd")
                    price_val: float | None = None
                    if raw_price is not None:
                        try:
                            p = float(raw_price)
                            if p > 0:
                                price_val = round(p, 2)
                        except (TypeError, ValueError):
                            price_val = None
                    supplier = str(payload.get("supplier") or src or "")
                    offers_by_smiles.setdefault(smi, []).append(
                        (price_val, supplier, str(src or ""))
                    )
        finally:
            conn.close()

        for idx, smi in enumerate(canonical_isomeric_smiles):
            if not smi:
                continue
            offers: list[tuple[float | None, str, str]] = []
            for cand in taut_by_idx.get(idx, [smi]):
                if cand in offers_by_smiles:
                    offers.extend(offers_by_smiles[cand])
            if not offers:
                continue
            priced = [o for o in offers if o[0] is not None]
            sources = sorted({o[2] for o in offers if o[2]})
            if priced:
                best = min(priced, key=lambda o: o[0])
                results[idx]["min_price_usd_per_g"] = best[0]
                results[idx]["best_supplier"] = best[1] or None
            else:
                results[idx]["best_supplier"] = offers[0][1] or None
            results[idx]["offer_count"] = len(offers)
            results[idx]["price_sources"] = sources
        return results

    @staticmethod
    def _sqlite_query_set(db_path: Path, col: str, values: set[str]) -> set[str]:
        if not values:
            return set()
        hits: set[str] = set()
        vals = sorted(values)
        conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
        try:
            for start in range(0, len(vals), 900):
                chunk = vals[start : start + 900]
                placeholders = ",".join("?" for _ in chunk)
                cur = conn.execute(
                    f"SELECT DISTINCT {col} FROM stock_keys WHERE {col} IN ({placeholders})",
                    chunk,
                )
                hits.update(row[0] for row in cur.fetchall())
        finally:
            conn.close()
        return hits
