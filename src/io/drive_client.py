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

"""Google Drive API browser and selective lightweight sync (strictly Qt-free).

Matches the directory and configuration conventions of `postUtilities/copyBackInternal.py`:
- `<folder>/<JOB>/<case>/` (or `<folder>/<JOB>/CASES/<case>/`)
- `~/.config/caseSetup/drive.ini` (`CASESETUP_CONFIG` override) and `INTERNAL_DRIVE_*` env vars.
"""

from __future__ import annotations

import configparser
from dataclasses import dataclass, field
import io
import os
from pathlib import Path
import re
import threading
from typing import Any, Callable, Dict, List, Optional, Union

from .cache_manager import compute_file_md5

FOLDER_MIME_TYPE = "application/vnd.google-apps.folder"
DEFAULT_MIRROR_ROOT = Path.home() / ".cache" / "caseSetup" / "drive_mirror"

_ALWAYS_SKIP_FOLDER_PREFIXES = ("processor", "ensight")
_ALWAYS_SKIP_FOLDER_EXACT = frozenset({"meshes", "vtk"})
_MEDIA_REL_FOLDERS = frozenset(
    {
        "postprocessing/images",
        "postprocessing/meshimages",
        "postprocessing/movies",
        "postprocessing/meshmovies",
        "constant/trisurface",
    }
)
_HEAVY_EXTENSIONS = frozenset(
    {
        ".png",
        ".jpg",
        ".jpeg",
        ".mp4",
        ".avi",
        ".mov",
        ".stl",
        ".obj",
        ".vtp",
        ".vtu",
        ".vtk",
        ".gz",
    }
)
_LIGHTWEIGHT_EXACT_NAMES = frozenset(
    {
        "internalsetup",
        "fullcasesetupdict",
        "pvpostinternalsetup",
        "summary.csv",
        "dynamicmeshdict",
    }
)
_LIGHTWEIGHT_EXTENSIONS = frozenset({".dat", ".csv", ".log", ".out", ".txt", ".json"})


class DriveError(RuntimeError):
    """Base error for Google Drive client operations."""


class DriveConfigError(DriveError):
    """Raised when Drive settings or credentials are missing or invalid."""


class DriveDependencyError(DriveError):
    """Raised when `google-api-python-client` / `google-auth` are not installed."""


def clean_folder_id(value: str) -> str:
    """Extract a Drive folder ID from a raw ID or `/folders/<id>` URL."""
    cleaned = str(value).strip().strip("'\"").strip()
    match = re.search(r"/folders/([A-Za-z0-9_-]+)", cleaned)
    return match.group(1) if match else cleaned


@dataclass
class DriveSettings:
    """Resolved Google Drive folder ID and service-account credentials path."""

    folder_id: str
    credentials_path: str
    config_path: str


def load_drive_settings(
    folder_id: Optional[str] = None,
    config_file: Optional[Union[str, Path]] = None,
    credentials_file: Optional[Union[str, Path]] = None,
) -> DriveSettings:
    """Load Drive settings with precedence: explicit arg > env var > drive.ini."""
    config_dir = os.getenv("CASESETUP_CONFIG") or os.path.join("~", ".config", "caseSetup")
    default_cfg = os.path.join(config_dir, "drive.ini")
    default_creds = os.path.join(config_dir, "internal_cfd_credentials.json")

    cfg_path = os.path.expanduser(os.path.expandvars(str(config_file or default_cfg)))
    if config_file and not os.path.isfile(cfg_path):
        raise DriveConfigError(f"Drive config file not found: {cfg_path}")

    parser = configparser.ConfigParser()
    if os.path.isfile(cfg_path):
        parser.read(cfg_path, encoding="utf-8")
    from_file = parser["drive"] if parser.has_section("drive") else {}

    raw_folder = (
        folder_id
        or os.getenv("INTERNAL_DRIVE_FOLDER")
        or from_file.get("folderID", "")
    )
    resolved_folder = clean_folder_id(raw_folder)
    if not resolved_folder:
        raise DriveConfigError(
            f"No Drive folder ID configured (checked arg, INTERNAL_DRIVE_FOLDER, and {cfg_path})."
        )

    raw_creds = (
        str(credentials_file)
        if credentials_file
        else os.getenv("INTERNAL_DRIVE_CREDENTIALS") or from_file.get("credentials", default_creds)
    )
    resolved_creds = os.path.expanduser(os.path.expandvars(raw_creds))
    return DriveSettings(
        folder_id=resolved_folder,
        credentials_path=resolved_creds,
        config_path=cfg_path,
    )


@dataclass
class DriveItem:
    """Single file or folder item returned by Google Drive API."""

    id: str
    name: str
    mime_type: str
    md5_checksum: Optional[str] = None
    size: Optional[int] = None
    modified_time: Optional[str] = None

    @property
    def is_folder(self) -> bool:
        """Return True if this item is a Google Drive folder."""
        return self.mime_type == FOLDER_MIME_TYPE


@dataclass
class DriveCaseRef:
    """Reference to a remote case folder under `<JOB>/<case>`."""

    job_name: str
    case_name: str
    folder_id: str


@dataclass
class DriveDownloadSummary:
    """Summary of a selective Drive case sync."""

    case_dir: Path
    downloaded: List[str] = field(default_factory=list)
    skipped_unchanged: List[str] = field(default_factory=list)
    skipped_heavy: List[str] = field(default_factory=list)


def should_skip_folder(rel_folder_path: str, *, include_media: bool = False) -> bool:
    """Return True if a relative folder path should be pruned during Drive sync."""
    norm = rel_folder_path.replace("\\", "/").strip("/")
    if not norm:
        return False
    parts = [p for p in norm.split("/") if p]
    for part in parts:
        low = part.lower()
        if low in _ALWAYS_SKIP_FOLDER_EXACT or low.startswith(_ALWAYS_SKIP_FOLDER_PREFIXES):
            return True

    if not include_media:
        norm_low = norm.lower()
        for media_dir in _MEDIA_REL_FOLDERS:
            if norm_low == media_dir or norm_low.startswith(media_dir + "/"):
                return True
    return False


def is_lightweight_case_file(rel_path: str, *, include_media: bool = False) -> bool:
    """Return True if `rel_path` is a lightweight telemetry/setup/log file to sync."""
    norm = rel_path.replace("\\", "/").lstrip("/")
    if not norm:
        return False
    parent = os.path.dirname(norm)
    if parent and should_skip_folder(parent, include_media=include_media):
        return False

    name = os.path.basename(norm)
    name_low = name.lower()
    ext_low = os.path.splitext(name_low)[1]

    if include_media and norm.lower().startswith("postprocessing/") and ext_low in (".png", ".mp4"):
        return True

    if ext_low in _HEAVY_EXTENSIONS:
        return False

    if (
        name_low in _LIGHTWEIGHT_EXACT_NAMES
        or name_low.startswith(("log.", "dynamicmeshdict"))
    ):
        return True

    if ext_low in _LIGHTWEIGHT_EXTENSIONS:
        return True

    return False


class GoogleDriveClient:
    """Google Drive v3 browser and selective case downloader."""

    def __init__(
        self,
        settings: Optional[DriveSettings] = None,
        *,
        service: Any = None,
        mirror_root: Optional[Union[str, Path]] = None,
    ) -> None:
        self._folder_cache: Dict[str, List[DriveItem]] = {}
        self.mirror_root = (
            Path(mirror_root).expanduser().resolve()
            if mirror_root is not None
            else DEFAULT_MIRROR_ROOT
        )

        if service is not None:
            self.service = service
            self.settings = settings
            self.root_folder_id = settings.folder_id if settings is not None else "root"
            return

        resolved_settings = settings or load_drive_settings()
        try:
            from google.oauth2 import service_account  # type: ignore
            from googleapiclient.discovery import build  # type: ignore
        except ImportError as exc:
            raise DriveDependencyError(
                "google-api-python-client and google-auth are required for Google Drive access."
            ) from exc

        if not os.path.isfile(resolved_settings.credentials_path):
            raise DriveConfigError(
                f"Drive credentials file not found: {resolved_settings.credentials_path}"
            )

        creds = service_account.Credentials.from_service_account_file(
            resolved_settings.credentials_path,
            scopes=["https://www.googleapis.com/auth/drive.readonly"],
        )
        self.service = build("drive", "v3", credentials=creds, cache_discovery=False)
        self.settings = resolved_settings
        self.root_folder_id = resolved_settings.folder_id

    def clear_listing_cache(self) -> None:
        """Clear cached folder listings."""
        self._folder_cache.clear()

    def list_folder(self, folder_id: str, *, use_cache: bool = True) -> List[DriveItem]:
        """List all non-trashed children of `folder_id` across all API pages."""
        if use_cache and folder_id in self._folder_cache:
            return list(self._folder_cache[folder_id])

        items: List[DriveItem] = []
        token: Optional[str] = None
        while True:
            result = (
                self.service.files()
                .list(
                    q=f"'{folder_id}' in parents and trashed = false",
                    fields="nextPageToken, files(id, name, mimeType, md5Checksum, size, modifiedTime)",
                    pageSize=1000,
                    pageToken=token,
                    includeItemsFromAllDrives=True,
                    supportsAllDrives=True,
                )
                .execute()
            )
            for raw in result.get("files", []):
                size_raw = raw.get("size")
                items.append(
                    DriveItem(
                        id=str(raw["id"]),
                        name=str(raw["name"]),
                        mime_type=str(raw.get("mimeType", "")),
                        md5_checksum=raw.get("md5Checksum"),
                        size=int(size_raw) if size_raw is not None else None,
                        modified_time=raw.get("modifiedTime"),
                    )
                )
            token = result.get("nextPageToken")
            if not token:
                break

        self._folder_cache[folder_id] = items
        return list(items)

    def list_jobs(self, *, use_cache: bool = True) -> List[DriveItem]:
        """List `<JOB>` folders under the configured Drive root folder."""
        children = self.list_folder(self.root_folder_id, use_cache=use_cache)
        jobs = [item for item in children if item.is_folder]
        jobs.sort(key=lambda item: item.name.lower())
        return jobs

    def list_cases(
        self,
        job_folder_id: str,
        job_name: str = "",
        *,
        use_cache: bool = True,
    ) -> List[DriveCaseRef]:
        """List `<case>` folders under `<JOB>` (supporting optional `CASES/` wrapper)."""
        children = self.list_folder(job_folder_id, use_cache=use_cache)
        folders = [item for item in children if item.is_folder]
        if len(folders) == 1 and folders[0].name == "CASES":
            sub_children = self.list_folder(folders[0].id, use_cache=use_cache)
            folders = [item for item in sub_children if item.is_folder]

        cases = [
            DriveCaseRef(job_name=job_name, case_name=f.name, folder_id=f.id)
            for f in folders
        ]
        cases.sort(key=lambda c: c.case_name.lower())
        return cases

    def download_file(self, file_id: str, dest_path: Path) -> None:
        """Download a single Drive file atomically to `dest_path`."""
        dest_path.parent.mkdir(parents=True, exist_ok=True)
        tmp_path = dest_path.with_name(dest_path.name + ".tmp")

        req = self.service.files().get_media(fileId=file_id, supportsAllDrives=True)

        downloaded_via_stream = False
        try:
            from googleapiclient.http import MediaIoBaseDownload  # type: ignore

            if hasattr(req, "uri"):
                with open(tmp_path, "wb") as fh:
                    downloader = MediaIoBaseDownload(fh, req)
                    done = False
                    while not done:
                        _, done = downloader.next_chunk()
                downloaded_via_stream = True
        except ImportError:
            pass

        if not downloaded_via_stream:
            data = req.execute()
            if isinstance(data, str):
                raw_bytes = data.encode("utf-8")
            elif isinstance(data, (bytes, bytearray)):
                raw_bytes = bytes(data)
            elif isinstance(data, io.BytesIO):
                raw_bytes = data.getvalue()
            else:
                raise DriveError(f"Unsupported get_media response type: {type(data)!r}")
            tmp_path.write_bytes(raw_bytes)

        os.replace(tmp_path, dest_path)

    def sync_case(
        self,
        case_folder_id: str,
        job_name: str,
        case_name: str,
        *,
        include_media: bool = False,
        progress_cb: Optional[Callable[[str], None]] = None,
        cancel_event: Optional[threading.Event] = None,
    ) -> DriveDownloadSummary:
        """Selectively mirror lightweight files for `<job_name>/<case_name>`."""
        safe_job = job_name.strip("/\\") or "_root"
        safe_case = case_name.strip("/\\") or "case"
        local_case_dir = self.mirror_root / safe_job / safe_case
        local_case_dir.mkdir(parents=True, exist_ok=True)

        summary = DriveDownloadSummary(case_dir=local_case_dir)
        queue: List[tuple[str, str]] = [(case_folder_id, "")]

        while queue:
            if cancel_event is not None and cancel_event.is_set():
                break
            folder_id, rel_dir = queue.pop(0)
            items = self.list_folder(folder_id, use_cache=False)

            for item in items:
                if cancel_event is not None and cancel_event.is_set():
                    break
                rel_path = f"{rel_dir}/{item.name}" if rel_dir else item.name
                if item.is_folder:
                    if should_skip_folder(rel_path, include_media=include_media):
                        summary.skipped_heavy.append(rel_path + "/")
                    else:
                        queue.append((item.id, rel_path))
                    continue

                if not is_lightweight_case_file(rel_path, include_media=include_media):
                    summary.skipped_heavy.append(rel_path)
                    continue

                dest_path = local_case_dir / rel_path
                if (
                    dest_path.is_file()
                    and item.md5_checksum
                    and compute_file_md5(dest_path) == item.md5_checksum
                ):
                    summary.skipped_unchanged.append(rel_path)
                    continue

                if progress_cb is not None:
                    progress_cb(f"Downloading {rel_path}...")
                self.download_file(item.id, dest_path)
                summary.downloaded.append(rel_path)

        return summary
