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

"""Unified incremental byte-range tailing interface (strictly Qt-free).

Supports local/SMB directories, Google Drive mirrors, and remote SSH/SFTP
clusters via `BaseTailSource` and `IncrementalTailSession`, while strictly
ignoring heavy OpenFOAM directories (`processor*`, `meshes/`, `EnSight*`).
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
import os
from pathlib import Path, PurePosixPath
from typing import Any, Dict, List, Optional, Union

IGNORED_DIR_PREFIXES: tuple[str, ...] = ("processor", "ensight")
IGNORED_DIR_EXACT: frozenset[str] = frozenset(
    {
        "meshes",
        "vtk",
        "images",
        "meshimages",
        "movies",
        "meshmovies",
        "trisurface",
    }
)

_TOP_LEVEL_TAILING_FILES: frozenset[str] = frozenset(
    {
        "internalsetup",
        "fullcasesetupdict",
        "pvpostinternalsetup",
        "summary.csv",
    }
)
_POST_PROCESSING_EXTENSIONS: frozenset[str] = frozenset({".dat", ".csv", ".txt"})


def normalize_rel_path(rel_path: str) -> str:
    """Normalize a case-relative path to POSIX forward slashes without leading `./`."""
    cleaned = str(rel_path).replace("\\", "/").strip()
    while cleaned.startswith("./"):
        cleaned = cleaned[2:]
    return cleaned.strip("/")


def is_ignored_dir_name(name: str) -> bool:
    """Return True if a directory name must be pruned from tailing."""
    lower = name.strip().lower()
    if not lower:
        return False
    if lower in IGNORED_DIR_EXACT:
        return True
    return any(lower.startswith(prefix) for prefix in IGNORED_DIR_PREFIXES)


def is_tailable_relative_path(rel_path: str) -> bool:
    """Return True if `rel_path` is a lightweight log, config, summary, or `.dat` file."""
    norm = normalize_rel_path(rel_path)
    if not norm:
        return False
    parts = PurePosixPath(norm).parts
    if not parts:
        return False

    for parent_part in parts[:-1]:
        if is_ignored_dir_name(parent_part):
            return False

    lower_parts = [p.lower() for p in parts]
    filename = lower_parts[-1]

    if len(parts) == 1:
        if filename in _TOP_LEVEL_TAILING_FILES:
            return True
        if filename.startswith("log.") or filename.endswith((".log", ".out")):
            return True
        return False

    if len(lower_parts) == 2 and lower_parts[0] == "constant" and lower_parts[1].startswith("dynamicmeshdict"):
        return True

    if lower_parts[0] == "postprocessing":
        suffix = PurePosixPath(filename).suffix.lower()
        return suffix in _POST_PROCESSING_EXTENSIONS

    return False


@dataclass(frozen=True)
class FileStat:
    """Metadata for a single tailable file."""

    rel_path: str
    size: int
    mtime: float = 0.0


@dataclass
class TailChunk:
    """Result of an incremental byte-range read."""

    rel_path: str
    offset: int
    data: bytes
    new_offset: int
    truncated: bool = False


@dataclass
class TailPollResult:
    """Summary of one `IncrementalTailSession.poll()` cycle."""

    updated_files: List[str] = field(default_factory=list)
    bytes_read: int = 0
    truncated_files: List[str] = field(default_factory=list)
    errors: List[str] = field(default_factory=list)


class BaseTailSource(ABC):
    """Abstract incremental byte-range reader for local, Drive, or SSH cases."""

    @abstractmethod
    def list_tailable_files(self) -> List[FileStat]:
        """Return stats for all tailable files in the case."""

    @abstractmethod
    def read_range(
        self,
        rel_path: str,
        offset: int,
        max_bytes: Optional[int] = None,
    ) -> TailChunk:
        """Read bytes starting at `offset` (resetting to 0 if the file shrank)."""

    def close(self) -> None:
        """Release any underlying resources."""

    def __enter__(self) -> "BaseTailSource":
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        self.close()


class LocalTailSource(BaseTailSource):
    """Incremental byte-range reader for local or SMB-mounted case directories."""

    def __init__(self, root_dir: Union[str, Path]) -> None:
        self.root_dir = Path(root_dir)

    def _resolve_safe(self, rel_path: str) -> Path:
        norm = normalize_rel_path(rel_path)
        root_resolved = self.root_dir.resolve()
        candidate = (root_resolved / norm).resolve()
        if candidate != root_resolved and root_resolved not in candidate.parents:
            raise ValueError(f"Path escapes case root: {rel_path!r}")
        return candidate

    def list_tailable_files(self) -> List[FileStat]:
        if not self.root_dir.is_dir():
            return []

        stats: List[FileStat] = []
        root_str = str(self.root_dir)
        for dirpath, dirnames, filenames in os.walk(root_str):
            # Prune ignored directories in-place so os.walk never descends into them
            dirnames[:] = sorted(d for d in dirnames if not is_ignored_dir_name(d))
            for fname in sorted(filenames):
                full_path = Path(dirpath) / fname
                rel = normalize_rel_path(os.path.relpath(full_path, root_str))
                if not is_tailable_relative_path(rel):
                    continue
                try:
                    st = full_path.stat()
                except OSError:
                    continue
                stats.append(FileStat(rel_path=rel, size=int(st.st_size), mtime=float(st.st_mtime)))
        return stats

    def read_range(
        self,
        rel_path: str,
        offset: int,
        max_bytes: Optional[int] = None,
    ) -> TailChunk:
        norm = normalize_rel_path(rel_path)
        target = self._resolve_safe(norm)
        if not target.is_file():
            return TailChunk(rel_path=norm, offset=0, data=b"", new_offset=0, truncated=False)

        st_size = target.stat().st_size
        start_offset = max(0, int(offset))
        truncated = False
        if st_size < start_offset:
            truncated = True
            start_offset = 0

        if st_size == start_offset:
            return TailChunk(
                rel_path=norm,
                offset=start_offset,
                data=b"",
                new_offset=start_offset,
                truncated=truncated,
            )

        with open(target, "rb") as fh:
            fh.seek(start_offset)
            data = fh.read() if max_bytes is None else fh.read(max(0, int(max_bytes)))

        return TailChunk(
            rel_path=norm,
            offset=start_offset,
            data=data,
            new_offset=start_offset + len(data),
            truncated=truncated,
        )


class DriveTailSource(BaseTailSource):
    """Polling tail source backed by `GoogleDriveClient.sync_case(..., include_media=False)`."""

    def __init__(
        self,
        client: Any,
        case_folder_id: str,
        job_name: str,
        case_name: str,
        mirror_dir: Optional[Union[str, Path]] = None,
    ) -> None:
        self.client = client
        self.case_folder_id = case_folder_id
        self.job_name = job_name
        self.case_name = case_name
        if mirror_dir is not None:
            self.mirror_dir = Path(mirror_dir)
        else:
            self.mirror_dir = Path(client.mirror_root) / job_name / case_name
        self._local = LocalTailSource(self.mirror_dir)

    def list_tailable_files(self) -> List[FileStat]:
        summary = self.client.sync_case(
            self.case_folder_id,
            self.job_name,
            self.case_name,
            include_media=False,
        )
        if summary is not None and getattr(summary, "case_dir", None) is not None:
            synced_dir = Path(summary.case_dir)
            if synced_dir != self.mirror_dir:
                self.mirror_dir = synced_dir
                self._local = LocalTailSource(self.mirror_dir)
        return self._local.list_tailable_files()

    def read_range(
        self,
        rel_path: str,
        offset: int,
        max_bytes: Optional[int] = None,
    ) -> TailChunk:
        return self._local.read_range(rel_path, offset, max_bytes=max_bytes)


class IncrementalTailSession:
    """Stateful byte-offset tracker and optional local mirror writer for any `BaseTailSource`."""

    def __init__(
        self,
        source: BaseTailSource,
        local_mirror_dir: Optional[Union[str, Path]] = None,
    ) -> None:
        self.source = source
        self.local_mirror_dir: Optional[Path] = (
            Path(local_mirror_dir) if local_mirror_dir is not None else None
        )
        self.offsets: Dict[str, int] = {}

    @property
    def local_case_dir(self) -> Optional[Path]:
        """Return the local directory containing mirrored/direct case files, if any."""
        if self.local_mirror_dir is not None:
            return self.local_mirror_dir
        if isinstance(self.source, LocalTailSource):
            return self.source.root_dir
        if isinstance(self.source, DriveTailSource):
            return self.source.mirror_dir
        return None

    def _apply_chunk_to_mirror(self, chunk: TailChunk) -> None:
        if self.local_mirror_dir is None:
            return
        mirror_root = self.local_mirror_dir.resolve()
        dest = (mirror_root / normalize_rel_path(chunk.rel_path)).resolve()
        if dest != mirror_root and mirror_root not in dest.parents:
            raise ValueError(f"Mirror path escapes root: {chunk.rel_path!r}")
        dest.parent.mkdir(parents=True, exist_ok=True)

        mode = "wb" if (chunk.truncated or chunk.offset == 0 or not dest.exists()) else "ab"
        with open(dest, mode) as fh:
            if chunk.data:
                fh.write(chunk.data)

    def read_new_bytes(
        self,
        rel_path: str,
        max_bytes: Optional[int] = None,
    ) -> TailChunk:
        """Read newly appended bytes for a single file and advance its tracked offset."""
        norm = normalize_rel_path(rel_path)
        prev_offset = self.offsets.get(norm, 0)
        chunk = self.source.read_range(norm, prev_offset, max_bytes=max_bytes)
        if chunk.data or chunk.truncated:
            self._apply_chunk_to_mirror(chunk)
        self.offsets[norm] = chunk.new_offset
        return chunk

    def poll(self, max_bytes_per_file: Optional[int] = None) -> TailPollResult:
        """Discover tailable files and incrementally read any new/truncated ranges."""
        result = TailPollResult()
        try:
            files = self.source.list_tailable_files()
        except Exception as exc:
            result.errors.append(str(exc))
            return result

        for fstat in files:
            norm = normalize_rel_path(fstat.rel_path)
            prev_offset = self.offsets.get(norm, 0)
            if fstat.size == prev_offset:
                continue
            try:
                chunk = self.source.read_range(
                    norm,
                    prev_offset,
                    max_bytes=max_bytes_per_file,
                )
            except Exception as exc:
                result.errors.append(f"{norm}: {exc}")
                continue

            if chunk.truncated:
                result.truncated_files.append(norm)
            if chunk.data or chunk.truncated:
                self._apply_chunk_to_mirror(chunk)
                result.updated_files.append(norm)
                result.bytes_read += len(chunk.data)
            self.offsets[norm] = chunk.new_offset

        return result

    def close(self) -> None:
        """Close the underlying `BaseTailSource`."""
        self.source.close()
