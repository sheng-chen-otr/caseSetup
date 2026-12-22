# Copyright (c) 2026 Zhi Sheng Chen
#
# Licensed under the PolyForm Noncommercial License 1.0.0 (the "License").
# You may not use this file except in compliance with the License. Any
# commercial use requires a separate commercial license from the copyright
# holder.
#
# You may obtain a copy of the License at:
#     https://polyformproject.org/licenses/noncommercial/1.0.0
#
# Or see the LICENSE file in the root of this repository.
#
# This software is provided "as is", without warranty of any kind, express or
# implied. See the License for the specific language governing permissions
# and limitations.

"""Local Parquet cache for parsed `TelemetryRun` objects (strictly Qt-free)."""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import shutil
import threading
from typing import Any, Callable, Dict, List, Optional, Tuple, Union

import numpy as np

try:
    import pyarrow as pa
    import pyarrow.parquet as pq
except ModuleNotFoundError:  # pragma: no cover
    pa = None  # type: ignore[assignment]
    pq = None  # type: ignore[assignment]

from ..core.models import (
    ChannelSeries,
    RunEvent,
    RunTransform,
    TelemetryRun,
)
from .base_loader import default_registry

CACHE_SCHEMA_VERSION = 1
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "caseSetup" / "telemetry_cache"

_SKIP_POST_DIRS = frozenset(
    {"images", "meshimages", "movies", "meshmovies", "meshes"}
)

_PARQUET_SCHEMA = (
    pa.schema(
        [
            ("channel_idx", pa.int32()),
            ("time_s", pa.float64()),
            ("theta_deg", pa.float64()),
            ("cycle_idx", pa.int64()),
            ("iteration", pa.int64()),
            ("values_si", pa.float64()),
            ("uncertainty_si", pa.float64()),
        ]
    )
    if pa is not None
    else None
)


def _require_pyarrow() -> None:
    if pa is None or pq is None:
        raise ModuleNotFoundError(
            "pyarrow is required for Parquet caching; install requirements-gui.txt"
        )


def _resolve_cache_dir(cache_dir: Optional[Union[str, Path]]) -> Path:
    if cache_dir is not None:
        return Path(cache_dir).expanduser().resolve()
    env_dir = os.getenv("INTERNAL_TELEMETRY_CACHE_DIR", "").strip()
    if env_dir:
        return Path(env_dir).expanduser().resolve()
    return DEFAULT_CACHE_DIR


def compute_file_md5(path: Path) -> str:
    """Compute hex MD5 digest for `path` in 1 MiB chunks."""
    digest = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _collect_case_files(case_root: Path) -> List[Path]:
    """Collect files relevant to `InternalSetupLoader` in deterministic order."""
    if not case_root.is_dir():
        return [case_root] if case_root.is_file() else []

    found: Dict[str, Path] = {}

    def _add(p: Path) -> None:
        if p.is_file():
            rel = p.relative_to(case_root).as_posix()
            found[rel] = p

    for name in ("fullCaseSetupDict", "internalSetup", "summary.csv"):
        _add(case_root / name)

    for pattern in ("*.log", "log.*", "slurm-*.out", "*.out"):
        for match in case_root.glob(pattern):
            _add(match)

    const_dir = case_root / "constant"
    if const_dir.is_dir():
        for match in sorted(const_dir.glob("dynamicMeshDict*")):
            _add(match)

    post_dir = case_root / "postProcessing"
    if post_dir.is_dir():
        for root, dirs, files in os.walk(post_dir):
            dirs[:] = [
                d
                for d in sorted(dirs)
                if d.lower() not in _SKIP_POST_DIRS and not d.startswith("processor")
            ]
            for fname in sorted(files):
                if fname.endswith(".dat"):
                    _add(Path(root) / fname)

    return [found[k] for k in sorted(found)]


def compute_case_fingerprint(
    case_dir: Union[str, Path],
    *,
    use_md5: bool = False,
) -> str:
    """Compute a deterministic SHA-256 fingerprint of a case's telemetry files."""
    case_root = Path(case_dir).expanduser().resolve()
    entries: List[List[Any]] = []
    for path in _collect_case_files(case_root):
        try:
            rel = path.relative_to(case_root).as_posix() if case_root.is_dir() else path.name
            st = path.stat()
            sig: Union[int, str] = compute_file_md5(path) if use_md5 else int(st.st_mtime_ns)
            entries.append([rel, int(st.st_size), sig])
        except OSError:
            continue

    payload = json.dumps(entries, separators=(",", ":"), ensure_ascii=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _serialize_event(ev: RunEvent) -> Dict[str, Any]:
    return {
        "event_type": ev.event_type,
        "time_s": ev.time_s,
        "theta_deg": ev.theta_deg,
        "cycle_idx": ev.cycle_idx,
        "iteration": ev.iteration,
        "label": ev.label,
        "severity": ev.severity,
        "details": dict(ev.details),
    }


def _deserialize_event(data: Dict[str, Any]) -> RunEvent:
    return RunEvent(
        event_type=str(data["event_type"]),
        time_s=float(data["time_s"]) if data.get("time_s") is not None else None,
        theta_deg=float(data["theta_deg"]) if data.get("theta_deg") is not None else None,
        cycle_idx=int(data["cycle_idx"]) if data.get("cycle_idx") is not None else None,
        iteration=int(data["iteration"]) if data.get("iteration") is not None else None,
        label=str(data.get("label", "")),
        severity=str(data.get("severity", "info")),
        details=dict(data.get("details") or {}),
    )


def _serialize_transform(tr: RunTransform) -> Dict[str, Any]:
    return {
        "theta_offset_deg": float(tr.theta_offset_deg),
        "y_scale": float(tr.y_scale),
        "y_offset": float(tr.y_offset),
        "filter_spec": dict(tr.filter_spec) if tr.filter_spec is not None else None,
    }


def _deserialize_transform(data: Optional[Dict[str, Any]]) -> RunTransform:
    if not data:
        return RunTransform()
    return RunTransform(
        theta_offset_deg=float(data.get("theta_offset_deg", 0.0)),
        y_scale=float(data.get("y_scale", 1.0)),
        y_offset=float(data.get("y_offset", 0.0)),
        filter_spec=dict(data["filter_spec"]) if data.get("filter_spec") is not None else None,
    )


class ParquetCacheManager:
    """Persistent local Parquet cache for `TelemetryRun` objects."""

    def __init__(
        self,
        cache_dir: Optional[Union[str, Path]] = None,
        *,
        use_md5: bool = False,
        enabled: bool = True,
    ) -> None:
        self.cache_dir = _resolve_cache_dir(cache_dir)
        self.use_md5 = use_md5
        self.enabled = enabled

    def entry_dir(self, source_path: Union[str, Path]) -> Path:
        """Return the cache subdirectory for `source_path`."""
        resolved = str(Path(source_path).expanduser().resolve())
        key = hashlib.sha256(resolved.encode("utf-8")).hexdigest()[:24]
        return self.cache_dir / key

    def get(
        self,
        source_path: Union[str, Path],
        *,
        fingerprint: Optional[str] = None,
    ) -> Optional[TelemetryRun]:
        """Load cached `TelemetryRun` if valid and matching fingerprint; else None."""
        if not self.enabled:
            return None

        edir = self.entry_dir(source_path)
        manifest_path = edir / "manifest.json"
        parquet_path = edir / "channels.parquet"
        if not manifest_path.is_file() or not parquet_path.is_file():
            return None

        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            if not isinstance(manifest, dict):
                return None
            if manifest.get("schema_version") != CACHE_SCHEMA_VERSION:
                return None

            expected_fp = (
                fingerprint
                if fingerprint is not None
                else compute_case_fingerprint(source_path, use_md5=self.use_md5)
            )
            if manifest.get("fingerprint") != expected_fp:
                return None

            _require_pyarrow()
            table = pq.read_table(parquet_path)
            col_time = table.column("time_s").to_numpy(zero_copy_only=False).astype(np.float64)
            col_theta = table.column("theta_deg").to_numpy(zero_copy_only=False).astype(np.float64)
            col_cyc = table.column("cycle_idx").to_numpy(zero_copy_only=False).astype(np.int64)
            col_iter = table.column("iteration").to_numpy(zero_copy_only=False).astype(np.int64)
            col_vals = table.column("values_si").to_numpy(zero_copy_only=False).astype(np.float64)
            col_unc = table.column("uncertainty_si").to_numpy(zero_copy_only=False).astype(np.float64)

            channels: Dict[str, ChannelSeries] = {}
            for spec in manifest.get("channel_specs", []):
                start = int(spec["row_start"])
                count = int(spec["row_count"])
                end = start + count
                ch = ChannelSeries(
                    name=str(spec["name"]),
                    canonical_key=str(spec["canonical_key"]),
                    dimension=str(spec["dimension"]),
                    source_unit=str(spec["source_unit"]),
                    display_unit=str(spec["display_unit"]),
                    time_s=col_time[start:end].copy() if spec.get("has_time_s") else None,
                    theta_deg=col_theta[start:end].copy() if spec.get("has_theta_deg") else None,
                    cycle_idx=col_cyc[start:end].copy() if spec.get("has_cycle_idx") else None,
                    iteration=col_iter[start:end].copy() if spec.get("has_iteration") else None,
                    values_si=col_vals[start:end].copy(),
                    unit_verified=bool(spec.get("unit_verified", True)),
                    source_file=str(spec.get("source_file", "")),
                    group=str(spec.get("group", "")),
                    uncertainty_si=(
                        col_unc[start:end].copy() if spec.get("has_uncertainty_si") else None
                    ),
                )
                channels[ch.name] = ch

            events = [_deserialize_event(e) for e in manifest.get("events", [])]
            transform = _deserialize_transform(manifest.get("transform"))

            return TelemetryRun(
                run_id=str(manifest["run_id"]),
                name=str(manifest["name"]),
                source_path=str(manifest.get("source_path", source_path)),
                source_type=str(manifest.get("source_type", "cfd")),
                run_mode=str(manifest.get("run_mode", "transient")),
                channels=channels,
                metadata={str(k): str(v) for k, v in (manifest.get("metadata") or {}).items()},
                summary_metrics=dict(manifest.get("summary_metrics") or {}),
                events=events,
                transform=transform,
                warnings=[str(w) for w in (manifest.get("warnings") or [])],
            )
        except Exception:
            return None

    def put(
        self,
        run: TelemetryRun,
        *,
        source_path: Optional[Union[str, Path]] = None,
        fingerprint: Optional[str] = None,
    ) -> Path:
        """Write `run` to the local Parquet cache atomically and return `entry_dir`."""
        src = source_path if source_path is not None else run.source_path
        edir = self.entry_dir(src)
        edir.mkdir(parents=True, exist_ok=True)

        fp = (
            fingerprint
            if fingerprint is not None
            else compute_case_fingerprint(src, use_md5=self.use_md5)
        )

        idx_chunks: List[np.ndarray] = []
        time_chunks: List[np.ndarray] = []
        theta_chunks: List[np.ndarray] = []
        cyc_chunks: List[np.ndarray] = []
        iter_chunks: List[np.ndarray] = []
        val_chunks: List[np.ndarray] = []
        unc_chunks: List[np.ndarray] = []
        channel_specs: List[Dict[str, Any]] = []

        row_cursor = 0
        for ch_idx, ch in enumerate(run.channels.values()):
            n = len(ch.values_si)
            idx_chunks.append(np.full(n, ch_idx, dtype=np.int32))
            time_chunks.append(
                ch.time_s.astype(np.float64, copy=False)
                if ch.time_s is not None
                else np.full(n, np.nan, dtype=np.float64)
            )
            theta_chunks.append(
                ch.theta_deg.astype(np.float64, copy=False)
                if ch.theta_deg is not None
                else np.full(n, np.nan, dtype=np.float64)
            )
            cyc_chunks.append(
                ch.cycle_idx.astype(np.int64, copy=False)
                if ch.cycle_idx is not None
                else np.zeros(n, dtype=np.int64)
            )
            iter_chunks.append(
                ch.iteration.astype(np.int64, copy=False)
                if ch.iteration is not None
                else np.zeros(n, dtype=np.int64)
            )
            val_chunks.append(ch.values_si.astype(np.float64, copy=False))
            unc_chunks.append(
                ch.uncertainty_si.astype(np.float64, copy=False)
                if ch.uncertainty_si is not None
                else np.full(n, np.nan, dtype=np.float64)
            )

            channel_specs.append(
                {
                    "name": ch.name,
                    "canonical_key": ch.canonical_key,
                    "dimension": ch.dimension,
                    "source_unit": ch.source_unit,
                    "display_unit": ch.display_unit,
                    "unit_verified": bool(ch.unit_verified),
                    "source_file": ch.source_file,
                    "group": ch.group,
                    "has_time_s": ch.time_s is not None,
                    "has_theta_deg": ch.theta_deg is not None,
                    "has_cycle_idx": ch.cycle_idx is not None,
                    "has_iteration": ch.iteration is not None,
                    "has_uncertainty_si": ch.uncertainty_si is not None,
                    "row_start": row_cursor,
                    "row_count": n,
                }
            )
            row_cursor += n

        _require_pyarrow()
        if row_cursor == 0:
            table = pa.table(
                {
                    "channel_idx": pa.array([], type=pa.int32()),
                    "time_s": pa.array([], type=pa.float64()),
                    "theta_deg": pa.array([], type=pa.float64()),
                    "cycle_idx": pa.array([], type=pa.int64()),
                    "iteration": pa.array([], type=pa.int64()),
                    "values_si": pa.array([], type=pa.float64()),
                    "uncertainty_si": pa.array([], type=pa.float64()),
                },
                schema=_PARQUET_SCHEMA,
            )
        else:
            table = pa.table(
                {
                    "channel_idx": pa.array(np.concatenate(idx_chunks), type=pa.int32()),
                    "time_s": pa.array(np.concatenate(time_chunks), type=pa.float64()),
                    "theta_deg": pa.array(np.concatenate(theta_chunks), type=pa.float64()),
                    "cycle_idx": pa.array(np.concatenate(cyc_chunks), type=pa.int64()),
                    "iteration": pa.array(np.concatenate(iter_chunks), type=pa.int64()),
                    "values_si": pa.array(np.concatenate(val_chunks), type=pa.float64()),
                    "uncertainty_si": pa.array(np.concatenate(unc_chunks), type=pa.float64()),
                },
                schema=_PARQUET_SCHEMA,
            )

        manifest = {
            "schema_version": CACHE_SCHEMA_VERSION,
            "source_path": str(src),
            "fingerprint": fp,
            "run_id": run.run_id,
            "name": run.name,
            "source_type": run.source_type,
            "run_mode": run.run_mode,
            "metadata": dict(run.metadata),
            "summary_metrics": dict(run.summary_metrics),
            "events": [_serialize_event(e) for e in run.events],
            "transform": _serialize_transform(run.transform),
            "warnings": list(run.warnings),
            "channel_specs": channel_specs,
        }

        tmp_suffix = f".{os.getpid()}.{threading.get_ident()}.tmp"
        tmp_parquet = edir / f"channels.parquet{tmp_suffix}"
        final_parquet = edir / "channels.parquet"
        pq.write_table(table, tmp_parquet, compression="snappy")
        os.replace(tmp_parquet, final_parquet)

        tmp_manifest = edir / f"manifest.json{tmp_suffix}"
        final_manifest = edir / "manifest.json"
        tmp_manifest.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        os.replace(tmp_manifest, final_manifest)

        return edir

    def load_or_parse(
        self,
        source_path: Union[str, Path],
        loader_fn: Optional[Callable[[Union[str, Path]], TelemetryRun]] = None,
    ) -> Tuple[TelemetryRun, bool]:
        """Return `(run, cache_hit)` using cache when valid, otherwise `loader_fn`."""
        fp = compute_case_fingerprint(source_path, use_md5=self.use_md5) if self.enabled else None
        if self.enabled:
            cached = self.get(source_path, fingerprint=fp)
            if cached is not None:
                return cached, True

        parse = loader_fn or default_registry.load
        run = parse(source_path)
        if self.enabled:
            self.put(run, source_path=source_path, fingerprint=fp)
        return run, False

    def invalidate(self, source_path: Union[str, Path]) -> bool:
        """Remove cached entry for `source_path`. Returns True if an entry existed."""
        edir = self.entry_dir(source_path)
        if edir.is_dir():
            shutil.rmtree(edir, ignore_errors=True)
            return True
        return False

    def clear(self) -> int:
        """Delete all cache entries under `self.cache_dir`. Returns count removed."""
        if not self.cache_dir.is_dir():
            return 0
        removed = 0
        for child in self.cache_dir.iterdir():
            if child.is_dir():
                shutil.rmtree(child, ignore_errors=True)
                removed += 1
        return removed

    def stats(self) -> Dict[str, Any]:
        """Return summary statistics (`entries`, `total_bytes`, `cache_dir`)."""
        if not self.cache_dir.is_dir():
            return {"entries": 0, "total_bytes": 0, "cache_dir": str(self.cache_dir)}
        entries = 0
        total_bytes = 0
        for child in self.cache_dir.iterdir():
            if child.is_dir() and (child / "manifest.json").is_file():
                entries += 1
                for p in child.rglob("*"):
                    if p.is_file():
                        try:
                            total_bytes += p.stat().st_size
                        except OSError:
                            pass
        return {
            "entries": entries,
            "total_bytes": total_bytes,
            "cache_dir": str(self.cache_dir),
        }
