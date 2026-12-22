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

"""Data ingestion, log parsing, and loader registry (UI-agnostic)."""

from __future__ import annotations

from .base_loader import BaseDataLoader, LoaderRegistry, default_registry, load_telemetry
from .cache_manager import ParquetCacheManager, compute_case_fingerprint
from .csv_loader import (
    CsvColumnConfig,
    CsvDataLoader,
    CsvImportConfig,
    CsvPreview,
    inspect_csv_preview,
)
from .drive_client import (
    DriveCaseRef,
    DriveDownloadSummary,
    DriveItem,
    DriveSettings,
    GoogleDriveClient,
    load_drive_settings,
)
from .internal_loader import InternalSetupLoader, parse_summary_csv
from .log_parser import LogParseResult, parse_case_logs
from .ssh_tailer import (
    BaseSSHTransport,
    ParamikoTransport,
    SSHControlMasterTransport,
    SSHDependencyError,
    SSHHostEntry,
    SSHTailError,
    SSHTailSource,
    SlurmJob,
    create_ssh_transport,
    parse_squeue_output,
    parse_ssh_config,
    query_squeue,
)
from .tail_source import (
    BaseTailSource,
    DriveTailSource,
    FileStat,
    IncrementalTailSession,
    LocalTailSource,
    TailChunk,
    TailPollResult,
    is_tailable_relative_path,
)

__all__ = [
    "BaseDataLoader",
    "BaseSSHTransport",
    "BaseTailSource",
    "CsvColumnConfig",
    "CsvDataLoader",
    "CsvImportConfig",
    "CsvPreview",
    "DriveCaseRef",
    "DriveDownloadSummary",
    "DriveItem",
    "DriveSettings",
    "DriveTailSource",
    "FileStat",
    "GoogleDriveClient",
    "IncrementalTailSession",
    "InternalSetupLoader",
    "LoaderRegistry",
    "LocalTailSource",
    "LogParseResult",
    "ParamikoTransport",
    "ParquetCacheManager",
    "SSHControlMasterTransport",
    "SSHDependencyError",
    "SSHHostEntry",
    "SSHTailError",
    "SSHTailSource",
    "SlurmJob",
    "TailChunk",
    "TailPollResult",
    "compute_case_fingerprint",
    "create_ssh_transport",
    "default_registry",
    "inspect_csv_preview",
    "is_tailable_relative_path",
    "load_drive_settings",
    "load_telemetry",
    "parse_case_logs",
    "parse_squeue_output",
    "parse_ssh_config",
    "parse_summary_csv",
    "query_squeue",
]
