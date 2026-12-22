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

"""Non-blocking Google Drive browser dialog for `<folder>/<JOB>/<case>/`."""

from __future__ import annotations

import threading
from typing import List, Optional

from PySide6.QtCore import QObject, QRunnable, Qt, QThreadPool, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QDialog,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..io.drive_client import (
    DriveCaseRef,
    DriveDownloadSummary,
    DriveItem,
    GoogleDriveClient,
)
from .theme import TEXT_SECONDARY


class _DriveJobWorkerSignals(QObject):
    finished = Signal(object)
    failed = Signal(str)


class _DriveJobsWorker(QRunnable):
    def __init__(self, client: GoogleDriveClient, cancel_event: threading.Event) -> None:
        super().__init__()
        self.client = client
        self.cancel_event = cancel_event
        self.signals = _DriveJobWorkerSignals()

    def run(self) -> None:
        if self.cancel_event.is_set():
            return
        try:
            jobs = self.client.list_jobs(use_cache=False)
        except Exception as exc:  # pragma: no cover - defensive
            if not self.cancel_event.is_set():
                self.signals.failed.emit(str(exc))
            return
        if not self.cancel_event.is_set():
            self.signals.finished.emit(jobs)


class _DriveCasesWorkerSignals(QObject):
    finished = Signal(str, object)
    failed = Signal(str)


class _DriveCasesWorker(QRunnable):
    def __init__(
        self,
        client: GoogleDriveClient,
        job_id: str,
        job_name: str,
        cancel_event: threading.Event,
    ) -> None:
        super().__init__()
        self.client = client
        self.job_id = job_id
        self.job_name = job_name
        self.cancel_event = cancel_event
        self.signals = _DriveCasesWorkerSignals()

    def run(self) -> None:
        if self.cancel_event.is_set():
            return
        try:
            cases = self.client.list_cases(self.job_id, self.job_name, use_cache=False)
        except Exception as exc:  # pragma: no cover - defensive
            if not self.cancel_event.is_set():
                self.signals.failed.emit(str(exc))
            return
        if not self.cancel_event.is_set():
            self.signals.finished.emit(self.job_id, cases)


class _DriveSyncWorkerSignals(QObject):
    progress = Signal(str)
    finished = Signal(object)
    failed = Signal(str)


class _DriveSyncWorker(QRunnable):
    def __init__(
        self,
        client: GoogleDriveClient,
        case_ref: DriveCaseRef,
        include_media: bool,
        cancel_event: threading.Event,
    ) -> None:
        super().__init__()
        self.client = client
        self.case_ref = case_ref
        self.include_media = include_media
        self.cancel_event = cancel_event
        self.signals = _DriveSyncWorkerSignals()

    def run(self) -> None:
        if self.cancel_event.is_set():
            return
        try:
            summary = self.client.sync_case(
                self.case_ref.folder_id,
                self.case_ref.job_name,
                self.case_ref.case_name,
                include_media=self.include_media,
                progress_cb=lambda msg: self.signals.progress.emit(msg),
                cancel_event=self.cancel_event,
            )
        except Exception as exc:  # pragma: no cover - defensive
            if not self.cancel_event.is_set():
                self.signals.failed.emit(str(exc))
            return
        if not self.cancel_event.is_set():
            self.signals.finished.emit(summary)


class DriveBrowserDialog(QDialog):
    """Browse `<folder>/<JOB>/<case>/` on Google Drive and selectively sync lightweight files."""

    case_synced = Signal(str)

    def __init__(
        self,
        client: Optional[GoogleDriveClient] = None,
        parent: Optional[QWidget] = None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Open Case from Google Drive")
        self.resize(560, 460)

        self._client = client
        self._cancel_event = threading.Event()
        self._active_workers: List[QRunnable] = []
        self._job_items: dict[str, QTreeWidgetItem] = {}

        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(8)

        info = QLabel(
            "Select a remote case folder to selectively download setup, log, and .dat telemetry files.",
            self,
        )
        info.setWordWrap(True)
        info.setStyleSheet(f"color: {TEXT_SECONDARY};")
        layout.addWidget(info)

        self.tree = QTreeWidget(self)
        self.tree.setHeaderLabels(["Job / Case", "Folder ID"])
        self.tree.setColumnWidth(0, 320)
        self.tree.itemExpanded.connect(self._on_job_expanded)
        self.tree.itemDoubleClicked.connect(self._on_item_double_clicked)
        layout.addWidget(self.tree, 1)

        opts_row = QHBoxLayout()
        self.include_media_cb = QCheckBox("Include images/movies", self)
        self.include_media_cb.setChecked(False)
        opts_row.addWidget(self.include_media_cb)
        opts_row.addStretch(1)
        layout.addLayout(opts_row)

        self.status_label = QLabel("Ready", self)
        self.status_label.setStyleSheet(f"color: {TEXT_SECONDARY};")
        layout.addWidget(self.status_label)

        btn_row = QHBoxLayout()
        self.refresh_btn = QPushButton("Refresh", self)
        self.refresh_btn.clicked.connect(self.refresh_jobs)
        btn_row.addWidget(self.refresh_btn)

        btn_row.addStretch(1)

        self.sync_btn = QPushButton("Sync & Load Case", self)
        self.sync_btn.clicked.connect(self.sync_selected_case)
        btn_row.addWidget(self.sync_btn)

        self.close_btn = QPushButton("Close", self)
        self.close_btn.clicked.connect(self.reject)
        btn_row.addWidget(self.close_btn)
        layout.addLayout(btn_row)

        if self._client is not None:
            self.refresh_jobs()

    def _ensure_client(self) -> Optional[GoogleDriveClient]:
        if self._client is not None:
            return self._client
        try:
            self._client = GoogleDriveClient()
            return self._client
        except Exception as exc:
            self.status_label.setText(f"Drive unavailable: {exc}")
            return None

    def refresh_jobs(self) -> None:
        """Fetch `<JOB>` folders asynchronously."""
        client = self._ensure_client()
        if client is None:
            return
        self.tree.clear()
        self._job_items.clear()
        self.status_label.setText("Listing Drive job folders...")
        worker = _DriveJobsWorker(client, self._cancel_event)
        self._active_workers.append(worker)
        worker.signals.finished.connect(lambda jobs, w=worker: self._on_jobs_loaded(w, jobs))
        worker.signals.failed.connect(lambda msg, w=worker: self._on_worker_failed(w, msg))
        QThreadPool.globalInstance().start(worker)

    def _drop_worker(self, worker: QRunnable) -> None:
        if worker in self._active_workers:
            self._active_workers.remove(worker)

    def _on_jobs_loaded(self, worker: QRunnable, jobs: List[DriveItem]) -> None:
        self._drop_worker(worker)
        self.tree.clear()
        self._job_items.clear()
        for job in jobs:
            item = QTreeWidgetItem(self.tree, [job.name, job.id])
            item.setData(0, Qt.UserRole, ("job", job))
            # Placeholder child so expand arrow appears
            placeholder = QTreeWidgetItem(item, ["Loading cases…", ""])
            placeholder.setData(0, Qt.UserRole, ("placeholder", None))
            self._job_items[job.id] = item
        self.status_label.setText(f"Found {len(jobs)} job folder(s).")

    def _on_job_expanded(self, item: QTreeWidgetItem) -> None:
        payload = item.data(0, Qt.UserRole)
        if not payload or payload[0] != "job":
            return
        if item.childCount() == 1:
            first_payload = item.child(0).data(0, Qt.UserRole)
            if not first_payload or first_payload[0] != "placeholder":
                return
        else:
            return

        client = self._ensure_client()
        if client is None:
            return
        job: DriveItem = payload[1]
        self.status_label.setText(f"Listing cases in {job.name}...")
        worker = _DriveCasesWorker(client, job.id, job.name, self._cancel_event)
        self._active_workers.append(worker)
        worker.signals.finished.connect(lambda jid, cases, w=worker: self._on_cases_loaded(w, jid, cases))
        worker.signals.failed.connect(lambda msg, w=worker: self._on_worker_failed(w, msg))
        QThreadPool.globalInstance().start(worker)

    def _on_cases_loaded(self, worker: QRunnable, job_id: str, cases: List[DriveCaseRef]) -> None:
        self._drop_worker(worker)
        parent = self._job_items.get(job_id)
        if parent is None:
            return
        parent.takeChildren()
        for case_ref in cases:
            child = QTreeWidgetItem(parent, [case_ref.case_name, case_ref.folder_id])
            child.setData(0, Qt.UserRole, ("case", case_ref))
        self.status_label.setText(f"Loaded {len(cases)} case(s).")

    def _on_item_double_clicked(self, item: QTreeWidgetItem, _col: int) -> None:
        payload = item.data(0, Qt.UserRole)
        if payload and payload[0] == "case":
            self.sync_selected_case()

    def selected_case_ref(self) -> Optional[DriveCaseRef]:
        """Return the currently selected `DriveCaseRef`, or None."""
        item = self.tree.currentItem()
        if item is None:
            return None
        payload = item.data(0, Qt.UserRole)
        if payload and payload[0] == "case":
            return payload[1]
        return None

    def sync_selected_case(self) -> None:
        """Selectively sync the selected case folder in `QThreadPool`."""
        case_ref = self.selected_case_ref()
        if case_ref is None:
            self.status_label.setText("Select a case folder first.")
            return
        client = self._ensure_client()
        if client is None:
            return

        self.sync_btn.setEnabled(False)
        self.status_label.setText(f"Syncing {case_ref.job_name}/{case_ref.case_name}...")
        worker = _DriveSyncWorker(
            client,
            case_ref,
            self.include_media_cb.isChecked(),
            self._cancel_event,
        )
        self._active_workers.append(worker)
        worker.signals.progress.connect(self.status_label.setText)
        worker.signals.finished.connect(lambda summary, w=worker: self._on_sync_finished(w, summary))
        worker.signals.failed.connect(lambda msg, w=worker: self._on_worker_failed(w, msg))
        QThreadPool.globalInstance().start(worker)

    def _on_sync_finished(self, worker: QRunnable, summary: DriveDownloadSummary) -> None:
        self._drop_worker(worker)
        self.sync_btn.setEnabled(True)
        self.status_label.setText(
            f"Synced {len(summary.downloaded)} file(s), "
            f"{len(summary.skipped_unchanged)} unchanged, "
            f"{len(summary.skipped_heavy)} skipped."
        )
        self.case_synced.emit(str(summary.case_dir))
        self.accept()

    def _on_worker_failed(self, worker: QRunnable, msg: str) -> None:
        self._drop_worker(worker)
        self.sync_btn.setEnabled(True)
        self.status_label.setText(f"Error: {msg}")

    def closeEvent(self, event) -> None:
        self._cancel_event.set()
        QThreadPool.globalInstance().waitForDone(3000)
        super().closeEvent(event)

    def reject(self) -> None:
        self._cancel_event.set()
        super().reject()
