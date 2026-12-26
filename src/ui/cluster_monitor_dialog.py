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

"""Slurm `squeue` job monitor & SSH live-tail launcher dialog."""

from __future__ import annotations

from dataclasses import dataclass
import threading
from typing import Callable, List, Optional

from PySide6.QtCore import QObject, QRunnable, Qt, QThreadPool, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..io.ssh_tailer import (
    BaseSSHTransport,
    SSHHostEntry,
    SlurmJob,
    create_ssh_transport,
    parse_ssh_config,
    query_squeue,
)
from .theme import ACCENT_AMBER, ACCENT_CYAN, ACCENT_GREEN, TEXT_PRIMARY, TEXT_SECONDARY

TransportFactory = Callable[[str, str, Optional[str], Optional[str]], BaseSSHTransport]


@dataclass(frozen=True)
class ClusterTailRequest:
    """Parameters emitted when the user chooses a Slurm job to live-tail."""

    host: str
    user: str
    backend: str
    remote_case_dir: str
    job_id: str
    job_name: str
    poll_interval_s: float = 3.0
    control_path: Optional[str] = None


class _SqueueWorkerSignals(QObject):
    finished = Signal(object)
    failed = Signal(str)


class _SqueueWorker(QRunnable):
    """Background `QRunnable` executing `squeue -u <user>` over SSH."""

    def __init__(
        self,
        transport: BaseSSHTransport,
        user: Optional[str],
        cancel_event: threading.Event,
    ) -> None:
        super().__init__()
        self.transport = transport
        self.user = user
        self.cancel_event = cancel_event
        self.signals = _SqueueWorkerSignals()

    def run(self) -> None:
        if self.cancel_event.is_set():
            return
        try:
            jobs = query_squeue(self.transport, user=self.user)
        except Exception as exc:  # pragma: no cover - defensive
            if not self.cancel_event.is_set():
                self.signals.failed.emit(str(exc))
            return
        finally:
            try:
                self.transport.close()
            except Exception:
                pass
        if not self.cancel_event.is_set():
            self.signals.finished.emit(jobs)


class ClusterMonitorDialog(QDialog):
    """Slurm `squeue` job monitor dialog for launching non-blocking SSH tailing."""

    tail_requested = Signal(object)

    def __init__(
        self,
        *,
        ssh_hosts: Optional[List[SSHHostEntry]] = None,
        transport_factory: Optional[TransportFactory] = None,
        parent: Optional[QWidget] = None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Cluster Monitor — Slurm Jobs (SSH/SFTP)")
        self.resize(760, 440)

        self._ssh_hosts: List[SSHHostEntry] = (
            list(ssh_hosts) if ssh_hosts is not None else parse_ssh_config()
        )
        self._transport_factory = transport_factory
        self._cancel_event = threading.Event()
        self._active_workers: List[_SqueueWorker] = []
        self._jobs: List[SlurmJob] = []

        self._setup_ui()
        self._populate_hosts()

    def _setup_ui(self) -> None:
        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(8)

        # Connection bar
        conn_row = QHBoxLayout()
        conn_row.addWidget(QLabel("SSH Host:", self))
        self.host_combo = QComboBox(self)
        self.host_combo.setEditable(True)
        self.host_combo.setMinimumWidth(180)
        self.host_combo.currentIndexChanged.connect(self._on_host_changed)
        conn_row.addWidget(self.host_combo)

        conn_row.addWidget(QLabel("User:", self))
        self.user_edit = QLineEdit(self)
        self.user_edit.setPlaceholderText("$USER (optional)")
        self.user_edit.setMaximumWidth(130)
        conn_row.addWidget(self.user_edit)

        conn_row.addWidget(QLabel("Backend:", self))
        self.backend_combo = QComboBox(self)
        self.backend_combo.addItem("Auto (ControlMaster)", userData="auto")
        self.backend_combo.addItem("OpenSSH ControlMaster", userData="openssh")
        self.backend_combo.addItem("Paramiko (Key)", userData="paramiko")
        conn_row.addWidget(self.backend_combo)

        self.refresh_btn = QPushButton("Refresh Jobs", self)
        self.refresh_btn.clicked.connect(self.refresh_jobs)
        conn_row.addWidget(self.refresh_btn)
        layout.addLayout(conn_row)

        # Jobs table
        self.jobs_table = QTableWidget(0, 6, self)
        self.jobs_table.setHorizontalHeaderLabels(
            ["Job ID", "Case / Name", "State", "Elapsed", "Work Dir", "Partition"]
        )
        self.jobs_table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.jobs_table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.jobs_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.jobs_table.setAlternatingRowColors(True)
        self.jobs_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.jobs_table.horizontalHeader().setSectionResizeMode(4, QHeaderView.Stretch)
        self.jobs_table.itemSelectionChanged.connect(self._update_tail_btn_state)
        self.jobs_table.itemDoubleClicked.connect(lambda _item: self._emit_tail_selected())
        layout.addWidget(self.jobs_table, 1)

        # Bottom controls
        bottom_row = QHBoxLayout()
        bottom_row.addWidget(QLabel("Poll:", self))
        self.poll_combo = QComboBox(self)
        for sec in (2.0, 3.0, 5.0, 10.0):
            self.poll_combo.addItem(f"{int(sec)}s", userData=sec)
        self.poll_combo.setCurrentIndex(1)
        bottom_row.addWidget(self.poll_combo)

        self.status_label = QLabel(
            "Select an SSH host and click Refresh Jobs (ignores processor*, meshes/, EnSight*).",
            self,
        )
        self.status_label.setStyleSheet(f"color: {TEXT_SECONDARY};")
        bottom_row.addWidget(self.status_label, 1)

        self.tail_btn = QPushButton("Tail Selected Job", self)
        self.tail_btn.setEnabled(False)
        self.tail_btn.clicked.connect(self._emit_tail_selected)
        bottom_row.addWidget(self.tail_btn)

        self.close_btn = QPushButton("Close", self)
        self.close_btn.clicked.connect(self.reject)
        bottom_row.addWidget(self.close_btn)
        layout.addLayout(bottom_row)

    def _populate_hosts(self) -> None:
        self.host_combo.clear()
        for entry in self._ssh_hosts:
            self.host_combo.addItem(entry.alias, userData=entry)
        if self._ssh_hosts:
            self._on_host_changed(0)

    def _on_host_changed(self, idx: int) -> None:
        entry = self.host_combo.itemData(idx)
        if isinstance(entry, SSHHostEntry) and entry.user and not self.user_edit.text().strip():
            self.user_edit.setText(entry.user)

    def _build_transport(self, host: str, backend: str, user: Optional[str]) -> BaseSSHTransport:
        entry = self.host_combo.currentData()
        control_path = entry.control_path if isinstance(entry, SSHHostEntry) and entry.control_path else None
        if self._transport_factory is not None:
            return self._transport_factory(host, backend, user, control_path)
        return create_ssh_transport(
            host,
            backend=backend,
            user=user,
            control_path=control_path,
        )

    def refresh_jobs(self) -> None:
        """Poll `squeue -u <user>` in `QThreadPool` without blocking the UI."""
        host = self.host_combo.currentText().strip()
        if not host:
            self.status_label.setText("Enter or select an SSH host alias first.")
            return
        user = self.user_edit.text().strip() or None
        backend = str(self.backend_combo.currentData() or "auto")

        self.refresh_btn.setEnabled(False)
        self.status_label.setText(f"Querying squeue on {host}…")
        try:
            transport = self._build_transport(host, backend, user)
        except Exception as exc:
            self.refresh_btn.setEnabled(True)
            self.status_label.setText(f"SSH setup error: {exc}")
            return

        worker = _SqueueWorker(transport, user, self._cancel_event)
        self._active_workers.append(worker)
        worker.signals.finished.connect(lambda jobs, w=worker: self._on_jobs_loaded(w, jobs))
        worker.signals.failed.connect(lambda err, w=worker: self._on_jobs_failed(w, err))
        QThreadPool.globalInstance().start(worker)

    def _on_jobs_loaded(self, worker: _SqueueWorker, jobs: List[SlurmJob]) -> None:
        if worker in self._active_workers:
            self._active_workers.remove(worker)
        self.refresh_btn.setEnabled(True)
        self.set_jobs(jobs)
        self.status_label.setText(f"Found {len(jobs)} Slurm job(s).")

    def _on_jobs_failed(self, worker: _SqueueWorker, error_msg: str) -> None:
        if worker in self._active_workers:
            self._active_workers.remove(worker)
        self.refresh_btn.setEnabled(True)
        self.status_label.setText(f"squeue error: {error_msg}")

    def set_jobs(self, jobs: List[SlurmJob]) -> None:
        """Populate the job table with parsed `SlurmJob` entries."""
        self._jobs = list(jobs)
        self.jobs_table.setRowCount(len(self._jobs))
        state_colors = {
            "R": ACCENT_GREEN,
            "PD": ACCENT_AMBER,
            "CG": ACCENT_CYAN,
        }
        for row, job in enumerate(self._jobs):
            vals = [
                job.job_id,
                job.name,
                job.state,
                job.elapsed,
                job.work_dir,
                job.partition,
            ]
            for col, text in enumerate(vals):
                item = QTableWidgetItem(text)
                if col == 2:
                    item.setForeground(QColor(state_colors.get(job.state.upper(), TEXT_PRIMARY)))
                self.jobs_table.setItem(row, col, item)
        self._update_tail_btn_state()

    def _selected_job(self) -> Optional[SlurmJob]:
        row = self.jobs_table.currentRow()
        if 0 <= row < len(self._jobs):
            return self._jobs[row]
        return None

    def _update_tail_btn_state(self) -> None:
        job = self._selected_job()
        self.tail_btn.setEnabled(job is not None and bool(job.work_dir))

    def _emit_tail_selected(self) -> None:
        job = self._selected_job()
        if job is None or not job.work_dir:
            return
        entry = self.host_combo.currentData()
        control_path = entry.control_path if isinstance(entry, SSHHostEntry) and entry.control_path else None
        req = ClusterTailRequest(
            host=self.host_combo.currentText().strip(),
            user=self.user_edit.text().strip(),
            backend=str(self.backend_combo.currentData() or "auto"),
            remote_case_dir=job.work_dir,
            job_id=job.job_id,
            job_name=job.name,
            poll_interval_s=float(self.poll_combo.currentData() or 3.0),
            control_path=control_path,
        )
        self.tail_requested.emit(req)
        self.accept()

    def _cancel_and_wait(self) -> None:
        self._cancel_event.set()
        QThreadPool.globalInstance().waitForDone(3000)
        self._active_workers.clear()

    def reject(self) -> None:
        self._cancel_and_wait()
        super().reject()

    def closeEvent(self, event) -> None:  # pragma: no cover - Qt close hook
        self._cancel_and_wait()
        super().closeEvent(event)
