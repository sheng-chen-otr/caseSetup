"""Data ingestion, log parsing, and loader registry (UI-agnostic)."""

from __future__ import annotations

from .base_loader import BaseDataLoader, LoaderRegistry, default_registry, load_telemetry
from .cache_manager import ParquetCacheManager, compute_case_fingerprint
from .drive_client import (
    DriveCaseRef,
    DriveDownloadSummary,
    DriveItem,
    DriveSettings,
    GoogleDriveClient,
    load_drive_settings,
)
from .internal_loader import InternalSetupLoader
from .log_parser import LogParseResult, parse_case_logs

__all__ = [
    "BaseDataLoader",
    "DriveCaseRef",
    "DriveDownloadSummary",
    "DriveItem",
    "DriveSettings",
    "GoogleDriveClient",
    "InternalSetupLoader",
    "LoaderRegistry",
    "LogParseResult",
    "ParquetCacheManager",
    "compute_case_fingerprint",
    "default_registry",
    "load_drive_settings",
    "load_telemetry",
    "parse_case_logs",
]
