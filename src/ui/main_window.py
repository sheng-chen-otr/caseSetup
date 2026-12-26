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

"""Main MoTeC i2 Pro telemetry window shell and background case loader."""

from __future__ import annotations

from pathlib import Path
import sys
import threading
from typing import Dict, List, Optional, Union
import uuid

from PySide6.QtCore import QObject, QRunnable, Qt, QThreadPool, QTimer, Signal
from PySide6.QtGui import QAction, QColor, QIcon, QKeyEvent, QPainter, QPixmap
from PySide6.QtWidgets import (
    QApplication,
    QButtonGroup,
    QCheckBox,
    QColorDialog,
    QComboBox,
    QDockWidget,
    QFileDialog,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMenu,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QRadioButton,
    QSplitter,
    QStackedWidget,
    QTabBar,
    QTabWidget,
    QToolBar,
    QToolButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..core.models import ChannelSeries, RunTransform, TelemetryRun
from ..core.thermo_math import (
    MathChannelSpec,
    evaluate_math_channel,
    math_channels_for_run,
    merge_math_channel,
    steady_iteration_bounds,
)
from ..core.units import UNIT_PRESETS, compatible_units, get_unit_def
from ..core.workspace import (
    VALID_X_MODES,
    X_MODE_LABELS,
    AnnotationItem,
    CaseConfig,
    PlotPaneConfig,
    WorksheetConfig,
    WorkspaceState,
    map_time_to_theta,
)
from ..io.base_loader import default_registry
from ..io.cache_manager import ParquetCacheManager
from ..io.csv_loader import CsvDataLoader, CsvImportConfig
from ..io.internal_loader import InternalSetupLoader, apply_motion_file_to_run
from ..io.ssh_tailer import SSHTailSource
from ..io.tail_source import IncrementalTailSession, LocalTailSource, TailPollResult
from .cluster_monitor_dialog import ClusterMonitorDialog, ClusterTailRequest
from .csv_import_dialog import CsvImportDialog
from .cursor_table import CursorTableWidget, format_value
from .doe_scatter import DOEScatterWidget
from .drive_browser_dialog import DriveBrowserDialog
from .export_utils import (
    copy_image_to_clipboard,
    export_aligned_csv,
    export_plot_stack_png,
    export_plot_stack_svg,
    render_plot_stack_image,
    render_pv_image,
    render_steady_summary_image,
)
from .math_channel_dialog import MathChannelDialog
from .media_scrubber import MediaFrame, MediaScrubberWidget
from .plot_stack import PlotStackWidget, _FALLBACK_OVERRIDE_DIMENSIONS
from .pv_widget import PVDiagramWidget
from .setup_diff_widget import SetupDiffWidget
from .steady_balance_widget import SteadyBalanceWidget
from .theme import ACCENT_AMBER, TEXT_SECONDARY, TRACE_COLORS, apply_motec_theme, configure_pyqtgraph


class CaseLoadSignals(QObject):
    """Qt signals emitted by `CaseLoadWorker`."""

    progress = Signal(str)
    loaded = Signal(str, object)
    failed = Signal(str, str)


class CaseLoadWorker(QRunnable):
    """Background `QRunnable` that loads a telemetry case off the GUI thread."""

    def __init__(
        self,
        path: Union[str, Path],
        cache_manager: Optional[ParquetCacheManager] = None,
    ) -> None:
        super().__init__()
        self.path = str(path)
        self.cache_manager = cache_manager
        self.signals = CaseLoadSignals()
        self._cancel_event = threading.Event()

    def cancel(self) -> None:
        """Request cancellation before or after disk I/O."""
        self._cancel_event.set()

    def run(self) -> None:
        """Load the case via cache + `default_registry` and emit `loaded` or `failed`."""
        if self._cancel_event.is_set():
            return
        self.signals.progress.emit(f"Loading {Path(self.path).name}...")
        try:
            if self.cache_manager is not None:
                run, hit = self.cache_manager.load_or_parse(self.path)
                if hit and not self._cancel_event.is_set():
                    self.signals.progress.emit(f"Loaded {Path(self.path).name} (cached)")
            else:
                run = default_registry.load(self.path)
        except Exception as exc:  # pragma: no cover - defensive error path
            if not self._cancel_event.is_set():
                self.signals.failed.emit(self.path, str(exc))
            return
        if not self._cancel_event.is_set():
            self.signals.loaded.emit(self.path, run)


class _LiveTailPollSignals(QObject):
    """Qt signals emitted by `_LiveTailPollWorker`."""

    polled = Signal(str, object, object)
    failed = Signal(str, str)


class _LiveTailPollWorker(QRunnable):
    """Background `QRunnable` that polls an `IncrementalTailSession` and reloads on new data."""

    def __init__(
        self,
        session_id: str,
        session: IncrementalTailSession,
        cancel_event: threading.Event,
        *,
        force_parse: bool = False,
    ) -> None:
        super().__init__()
        self.session_id = session_id
        self.session = session
        self.cancel_event = cancel_event
        self.force_parse = force_parse
        self.signals = _LiveTailPollSignals()

    def run(self) -> None:
        if self.cancel_event.is_set():
            return
        try:
            poll_result = self.session.poll()
            if self.cancel_event.is_set():
                return
            run: Optional[TelemetryRun] = None
            case_dir = self.session.local_case_dir
            if (poll_result.updated_files or self.force_parse) and case_dir is not None and case_dir.is_dir():
                loader = InternalSetupLoader()
                if loader.can_load(case_dir):
                    run = loader.load(case_dir)
        except Exception as exc:  # pragma: no cover - defensive
            if not self.cancel_event.is_set():
                self.signals.failed.emit(self.session_id, str(exc))
            return
        if not self.cancel_event.is_set():
            self.signals.polled.emit(self.session_id, run, poll_result)


class _DetachedWorksheetWindow(QMainWindow):
    """Independent top-level window hosting a popped-out worksheet (plots or media)."""

    def __init__(
        self,
        ws: WorksheetConfig,
        content: QWidget,
        on_redock,
        *,
        plot_stack: Optional[PlotStackWidget] = None,
    ) -> None:
        super().__init__(None)
        self.ws = ws
        self.content = content
        self.plot_stack = plot_stack
        self._on_redock = on_redock
        self._redocked = False
        self._shutting_down = False

        self.setWindowTitle(f"{ws.name} — caseSetup Post Viewer")
        self.resize(1100, 720)

        toolbar = QToolBar("Worksheet", self)
        toolbar.setMovable(False)
        dock_btn = QPushButton("Dock Back to Main Window", self)
        dock_btn.clicked.connect(self.close)
        toolbar.addWidget(dock_btn)
        if plot_stack is not None:
            fit_btn = QPushButton("Fit View", self)
            fit_btn.clicked.connect(plot_stack.fit_all)
            toolbar.addWidget(fit_btn)
        self.addToolBar(toolbar)

        self.setCentralWidget(content)
        content.show()

    def force_close_without_redock(self) -> None:
        self._shutting_down = True
        if self.plot_stack is not None:
            self.plot_stack.close_cleanup()
        self.close()

    def closeEvent(self, event) -> None:
        if not self._shutting_down and not self._redocked:
            self._redocked = True
            self._on_redock(self)
        super().closeEvent(event)


class MainWindow(QMainWindow):
    """MoTeC i2 Pro CFD telemetry analysis main window."""

    case_loaded = Signal(str)
    case_load_failed = Signal(str, str)

    def __init__(
        self,
        parent: Optional[QWidget] = None,
        *,
        cache_manager: Optional[ParquetCacheManager] = None,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("caseSetup Post Viewer")
        self.resize(1400, 880)

        self.workspace: WorkspaceState = WorkspaceState.default_workspace()
        self.runs: Dict[str, TelemetryRun] = {}
        self.cache_manager: ParquetCacheManager = cache_manager or ParquetCacheManager()
        self._active_workers: List[CaseLoadWorker] = []
        self._pending_case_configs: Dict[str, CaseConfig] = {}
        self._syncing_pv_cursor: bool = False
        self._syncing_media_cursor: bool = False
        self._syncing_detached_cursor: bool = False
        self._detached_windows: List[_DetachedWorksheetWindow] = []
        self._overlay_actions: Dict[str, QAction] = {}
        self._tail_sessions: Dict[str, IncrementalTailSession] = {}
        self._tail_timers: Dict[str, QTimer] = {}
        self._tail_cancel_events: Dict[str, threading.Event] = {}
        self._tail_in_flight: set[str] = set()
        self._tail_workers: List[_LiveTailPollWorker] = []
        self._cursor_table_timer = QTimer(self)
        self._cursor_table_timer.setSingleShot(True)
        self._cursor_table_timer.setInterval(40)
        self._cursor_table_timer.timeout.connect(self._refresh_cursor_table)

        self._setup_ui()
        self._connect_signals()
        self._load_active_worksheet()

    def _setup_ui(self) -> None:
        # Menu bar
        menu_bar = self.menuBar()
        file_menu = menu_bar.addMenu("&File")
        open_act = QAction("Open Case…", self)
        open_act.triggered.connect(self._open_case_dialog)
        file_menu.addAction(open_act)

        drive_act = QAction("Open from Google Drive…", self)
        drive_act.triggered.connect(self._open_drive_dialog)
        file_menu.addAction(drive_act)

        import_csv_act = QAction("Import CSV…", self)
        import_csv_act.triggered.connect(self._import_csv_dialog)
        file_menu.addAction(import_csv_act)

        doe_act = QAction("Scan DOE Job Folder…", self)
        doe_act.triggered.connect(self._open_doe_scan_dialog)
        file_menu.addAction(doe_act)

        cluster_act = QAction("Cluster Monitor (SSH/Slurm)…", self)
        cluster_act.triggered.connect(self._open_cluster_monitor_dialog)
        file_menu.addAction(cluster_act)

        tail_local_act = QAction("Live Tail Local Folder…", self)
        tail_local_act.triggered.connect(self._open_live_tail_local_dialog)
        file_menu.addAction(tail_local_act)

        stop_tail_act = QAction("Stop Live Tailing", self)
        stop_tail_act.triggered.connect(lambda: self.stop_live_tail())
        file_menu.addAction(stop_tail_act)

        view_menu = menu_bar.addMenu("&View")
        self.media_view_act = QAction("Media Scrubber", self)
        view_menu.addAction(self.media_view_act)

        file_menu.addSeparator()

        save_ws_act = QAction("Save Workspace…", self)
        save_ws_act.triggered.connect(self._save_workspace_dialog)
        file_menu.addAction(save_ws_act)

        load_ws_act = QAction("Load Workspace…", self)
        load_ws_act.triggered.connect(self._load_workspace_dialog)
        file_menu.addAction(load_ws_act)

        file_menu.addSeparator()

        exp_png_act = QAction("Export Plot PNG…", self)
        exp_png_act.triggered.connect(self._export_plot_png_dialog)
        file_menu.addAction(exp_png_act)

        exp_svg_act = QAction("Export Plot SVG…", self)
        exp_svg_act.triggered.connect(self._export_plot_svg_dialog)
        file_menu.addAction(exp_svg_act)

        exp_csv_act = QAction("Export Aligned CSV…", self)
        exp_csv_act.triggered.connect(self._export_aligned_csv_dialog)
        file_menu.addAction(exp_csv_act)

        file_menu.addSeparator()

        clear_cache_act = QAction("Clear Parquet Cache", self)
        clear_cache_act.triggered.connect(self._clear_parquet_cache)
        file_menu.addAction(clear_cache_act)

        # Toolbar
        toolbar = QToolBar("Main Toolbar", self)
        toolbar.setMovable(False)
        self.addToolBar(toolbar)

        self.open_btn = QPushButton("Open Case…", self)
        self.open_btn.clicked.connect(self._open_case_dialog)
        toolbar.addWidget(self.open_btn)

        self.import_csv_btn = QPushButton("Import CSV…", self)
        self.import_csv_btn.setToolTip("Import an external CSV/TSV dataset for comparison")
        self.import_csv_btn.clicked.connect(self._import_csv_dialog)
        toolbar.addWidget(self.import_csv_btn)

        self.drive_btn = QPushButton("Drive…", self)
        self.drive_btn.clicked.connect(self._open_drive_dialog)
        toolbar.addWidget(self.drive_btn)

        self.cluster_btn = QPushButton("Cluster…", self)
        self.cluster_btn.clicked.connect(self._open_cluster_monitor_dialog)
        toolbar.addWidget(self.cluster_btn)

        self.media_btn = QPushButton("Media", self)
        self.media_btn.setToolTip("Open or switch to the Media Scrubber worksheet")
        toolbar.addWidget(self.media_btn)

        self.save_ws_btn = QPushButton("Save Workspace", self)
        self.save_ws_btn.clicked.connect(self._save_workspace_dialog)
        toolbar.addWidget(self.save_ws_btn)

        self.load_ws_btn = QPushButton("Load Workspace", self)
        self.load_ws_btn.clicked.connect(self._load_workspace_dialog)
        toolbar.addWidget(self.load_ws_btn)

        toolbar.addSeparator()
        toolbar.addWidget(QLabel(" X-Axis: ", self))
        self.x_mode_combo = QComboBox(self)
        for mode in VALID_X_MODES:
            self.x_mode_combo.addItem(X_MODE_LABELS[mode], userData=mode)
        toolbar.addWidget(self.x_mode_combo)

        toolbar.addWidget(QLabel(" Units: ", self))
        self.unit_preset_combo = QComboBox(self)
        for preset_name in UNIT_PRESETS:
            self.unit_preset_combo.addItem(preset_name, userData=preset_name)
        toolbar.addWidget(self.unit_preset_combo)

        toolbar.addSeparator()
        self.add_pane_btn = QPushButton("+ Pane", self)
        self.add_pane_btn.clicked.connect(self._on_add_pane)
        toolbar.addWidget(self.add_pane_btn)

        self.remove_pane_btn = QPushButton("- Pane", self)
        self.remove_pane_btn.clicked.connect(self._on_remove_pane)
        toolbar.addWidget(self.remove_pane_btn)

        self.add_ann_btn = QPushButton("Add Annotation", self)
        self.add_ann_btn.clicked.connect(self._on_add_annotation_clicked)
        toolbar.addWidget(self.add_ann_btn)

        self.clear_ref_btn = QPushButton("Clear Ref B", self)
        self.clear_ref_btn.clicked.connect(lambda: self.plot_stack.clear_cursor_b())
        toolbar.addWidget(self.clear_ref_btn)

        toolbar.addSeparator()
        self.math_btn = QPushButton("Math Channel…", self)
        self.math_btn.clicked.connect(self._open_math_channel_dialog)
        toolbar.addWidget(self.math_btn)

        self.log_y_btn = QPushButton("Log Y", self)
        self.log_y_btn.setCheckable(True)
        self.log_y_btn.clicked.connect(self._on_log_y_btn_clicked)
        toolbar.addWidget(self.log_y_btn)

        self.overlays_btn = QToolButton(self)
        self.overlays_btn.setText("Overlays")
        self.overlays_btn.setPopupMode(QToolButton.InstantPopup)
        overlays_menu = QMenu(self.overlays_btn)
        for ev_key, label in (
            ("courant_exceeded", "Co > 1"),
            ("p_max_iter", "P_MAX_ITER"),
            ("remesh_mass_fix", "Remesh"),
        ):
            act = QAction(label, overlays_menu)
            act.setCheckable(True)
            act.setChecked(self.workspace.overlay_visibility.get(ev_key, True))
            act.toggled.connect(lambda checked, k=ev_key: self._on_overlay_toggled(k, checked))
            overlays_menu.addAction(act)
            self._overlay_actions[ev_key] = act
        self.overlays_btn.setMenu(overlays_menu)
        toolbar.addWidget(self.overlays_btn)

        toolbar.addSeparator()
        self.copy_report_btn = QToolButton(self)
        self.copy_report_btn.setText("Copy for Report")
        self.copy_report_btn.setPopupMode(QToolButton.MenuButtonPopup)
        self.copy_report_btn.clicked.connect(self.copy_plot_stack_for_report)
        report_menu = QMenu(self.copy_report_btn)
        copy_stack_act = QAction("Copy Plot Stack (Light Theme)", report_menu)
        copy_stack_act.triggered.connect(self.copy_plot_stack_for_report)
        report_menu.addAction(copy_stack_act)
        copy_pv_act = QAction("Copy P–V Diagram (Light Theme)", report_menu)
        copy_pv_act.triggered.connect(self.copy_pv_for_report)
        report_menu.addAction(copy_pv_act)
        copy_steady_act = QAction("Copy Steady Summary (Light Theme)", report_menu)
        copy_steady_act.triggered.connect(self.copy_steady_for_report)
        report_menu.addAction(copy_steady_act)
        report_menu.addSeparator()
        save_png_act = QAction("Save Plot PNG…", report_menu)
        save_png_act.triggered.connect(self._export_plot_png_dialog)
        report_menu.addAction(save_png_act)
        save_svg_act = QAction("Save Plot SVG…", report_menu)
        save_svg_act.triggered.connect(self._export_plot_svg_dialog)
        report_menu.addAction(save_svg_act)
        save_csv_act = QAction("Export Aligned CSV…", report_menu)
        save_csv_act.triggered.connect(self._export_aligned_csv_dialog)
        report_menu.addAction(save_csv_act)
        self.copy_report_btn.setMenu(report_menu)
        toolbar.addWidget(self.copy_report_btn)

        # Center area: Worksheet TabBar + PlotStackWidget
        center_widget = QWidget(self)
        center_layout = QVBoxLayout(center_widget)
        center_layout.setContentsMargins(0, 0, 0, 0)
        center_layout.setSpacing(0)

        tab_row = QHBoxLayout()
        tab_row.setContentsMargins(4, 4, 4, 0)
        tab_row.setSpacing(4)
        self.worksheet_tabs = QTabBar(self)
        self.worksheet_tabs.setExpanding(False)
        self.worksheet_tabs.setTabsClosable(True)
        self.worksheet_tabs.setContextMenuPolicy(Qt.CustomContextMenu)
        self.worksheet_tabs.customContextMenuRequested.connect(self._show_worksheet_tab_context_menu)
        for ws in self.workspace.worksheets:
            self.worksheet_tabs.addTab(ws.name)
        self.add_tab_btn = QPushButton("+", self)
        self.add_tab_btn.setFixedWidth(26)
        self.add_tab_btn.setToolTip("Add Worksheet")
        self.add_tab_btn.clicked.connect(self.add_worksheet)
        tab_row.addWidget(self.worksheet_tabs)
        tab_row.addWidget(self.add_tab_btn)
        tab_row.addStretch(1)
        self.pop_out_tab_btn = QPushButton("Pop Out", self)
        self.pop_out_tab_btn.setToolTip("Pop the active worksheet out into its own floating window")
        self.pop_out_tab_btn.clicked.connect(lambda: self.pop_out_worksheet())
        tab_row.addWidget(self.pop_out_tab_btn)
        self.fit_view_btn = QPushButton("Fit View", self)
        self.fit_view_btn.setToolTip("Auto-range all plot panes to fit all data in frame")
        self.fit_view_btn.clicked.connect(lambda: self.plot_stack.fit_all())
        tab_row.addWidget(self.fit_view_btn)

        self.central_stack = QStackedWidget(center_widget)
        self.plot_stack = PlotStackWidget(initial_panes=3, parent=self.central_stack)
        self.plot_stack.set_all_overlay_visibility(self.workspace.overlay_visibility)
        self.media_scrubber = MediaScrubberWidget(self.central_stack)
        self.central_stack.addWidget(self.plot_stack)
        self.central_stack.addWidget(self.media_scrubber)
        center_layout.addLayout(tab_row)
        center_layout.addWidget(self.central_stack, 1)
        self.setCentralWidget(center_widget)

        # Left Dock: Case & Channel Tree (NO health badges)
        self.left_dock = QDockWidget("Cases & Channels", self)
        self.left_dock.setAllowedAreas(Qt.LeftDockWidgetArea | Qt.RightDockWidgetArea)
        left_container = QWidget(self.left_dock)
        left_layout = QVBoxLayout(left_container)
        left_layout.setContentsMargins(4, 4, 4, 4)
        left_layout.setSpacing(4)

        left_splitter = QSplitter(Qt.Vertical, left_container)

        # Cases tree
        cases_panel = QWidget(left_splitter)
        cases_layout = QVBoxLayout(cases_panel)
        cases_layout.setContentsMargins(0, 0, 0, 0)
        cases_layout.addWidget(QLabel("Cases (Baseline / Visible)", cases_panel))
        self.case_tree = QTreeWidget(cases_panel)
        self.case_tree.setHeaderLabels(["Vis", "Col", "Base", "Case"])
        self.case_tree.setRootIsDecorated(False)
        self.case_tree.setColumnWidth(0, 32)
        self.case_tree.setColumnWidth(1, 34)
        self.case_tree.setColumnWidth(2, 38)
        self.case_tree.setContextMenuPolicy(Qt.CustomContextMenu)
        self.case_tree.customContextMenuRequested.connect(self._show_case_context_menu)
        self.baseline_group = QButtonGroup(self)
        self.baseline_group.setExclusive(True)
        cases_layout.addWidget(self.case_tree)

        # Channels tree
        channels_panel = QWidget(left_splitter)
        channels_layout = QVBoxLayout(channels_panel)
        channels_layout.setContentsMargins(0, 0, 0, 0)
        self.channel_search = QLineEdit(channels_panel)
        self.channel_search.setPlaceholderText("Filter channels…")
        channels_layout.addWidget(self.channel_search)
        self.channel_tree = QTreeWidget(channels_panel)
        self.channel_tree.setHeaderLabels(["Channel", "Unit", "Cases"])
        self.channel_tree.setContextMenuPolicy(Qt.CustomContextMenu)
        channels_layout.addWidget(self.channel_tree)

        left_splitter.addWidget(cases_panel)
        left_splitter.addWidget(channels_panel)
        left_splitter.setStretchFactor(0, 1)
        left_splitter.setStretchFactor(1, 2)

        left_layout.addWidget(left_splitter)
        self.left_dock.setWidget(left_container)
        self.addDockWidget(Qt.LeftDockWidgetArea, self.left_dock)

        # Bottom Dock: Cursor Statistics Table
        self.bottom_dock = QDockWidget("Cursor Statistics", self)
        self.bottom_dock.setAllowedAreas(Qt.BottomDockWidgetArea | Qt.TopDockWidgetArea)
        self.cursor_table = CursorTableWidget(self.bottom_dock)
        self.bottom_dock.setWidget(self.cursor_table)
        self.addDockWidget(Qt.BottomDockWidgetArea, self.bottom_dock)

        # Right Dock: Physics (P–V / Steady Balance) & Setup Diff
        self.right_dock = QDockWidget("Physics & Diagnostics", self)
        self.right_dock.setAllowedAreas(Qt.RightDockWidgetArea | Qt.LeftDockWidgetArea)
        self.right_tabs = QTabWidget(self.right_dock)

        self.physics_stack = QStackedWidget(self.right_tabs)
        self.pv_widget = PVDiagramWidget(self.physics_stack)
        self.steady_widget = SteadyBalanceWidget(self.physics_stack)
        self.transient_notice = QLabel(
            "Transient Run Mode\n\nNo cyclic P–V loop or steady-state enthalpy balance.",
            self.physics_stack,
        )
        self.transient_notice.setAlignment(Qt.AlignCenter)
        self.transient_notice.setWordWrap(True)
        self.transient_notice.setStyleSheet(f"color: {TEXT_SECONDARY}; padding: 16px;")

        self.physics_stack.addWidget(self.pv_widget)       # index 0: cyclic
        self.physics_stack.addWidget(self.steady_widget)   # index 1: steady
        self.physics_stack.addWidget(self.transient_notice)  # index 2: transient

        self.setup_diff_widget = SetupDiffWidget(self.right_tabs)
        self.doe_widget = DOEScatterWidget(self.right_tabs)
        self.right_tabs.addTab(self.physics_stack, "Physics")
        self.right_tabs.addTab(self.setup_diff_widget, "Setup Diff")
        self.right_tabs.addTab(self.doe_widget, "DOE Scatter")
        self.right_dock.setWidget(self.right_tabs)
        self.addDockWidget(Qt.RightDockWidgetArea, self.right_dock)
        self.resizeDocks([self.right_dock], [380], Qt.Horizontal)

        self._loading_progress = QProgressBar(self)
        self._loading_progress.setRange(0, 0)
        self._loading_progress.setFixedWidth(140)
        self._loading_progress.setFixedHeight(14)
        self._loading_progress.setTextVisible(False)
        self._loading_progress.setVisible(False)
        self.statusBar().addPermanentWidget(self._loading_progress)
        self.statusBar().showMessage("Ready")

    def _connect_signals(self) -> None:
        self.x_mode_combo.currentIndexChanged.connect(self._on_x_mode_changed)
        self.unit_preset_combo.currentIndexChanged.connect(self._on_unit_preset_changed)
        self.worksheet_tabs.currentChanged.connect(self._on_worksheet_tab_changed)
        self.worksheet_tabs.tabCloseRequested.connect(self.close_worksheet)
        self.worksheet_tabs.tabBarDoubleClicked.connect(self.rename_worksheet)
        self.channel_search.textChanged.connect(self._rebuild_channel_tree)
        self.channel_tree.itemDoubleClicked.connect(self._on_channel_double_clicked)
        self.channel_tree.customContextMenuRequested.connect(self._on_channel_context_menu)

        self.plot_stack.cursor_a_changed.connect(self._on_cursors_updated)
        self.plot_stack.cursor_b_changed.connect(self._on_cursors_updated)
        self.plot_stack.display_unit_changed.connect(self._on_display_unit_changed)
        self.plot_stack.source_unit_overridden.connect(self.override_source_unit)
        self.plot_stack.annotation_requested.connect(self._on_annotation_requested)
        self.plot_stack.panes_changed.connect(self._refresh_cursor_table)
        self.plot_stack.focused_pane_changed.connect(self._on_focused_pane_changed)
        self.plot_stack.log_y_changed.connect(self._on_plot_log_y_changed)
        self.plot_stack.convergence_window_changed.connect(self._on_conv_window_changed)

        self.pv_widget.theta_hovered.connect(self._on_pv_theta_hovered)
        self.pv_widget.theta_clicked.connect(self._on_pv_theta_clicked)
        self.steady_widget.window_size_requested.connect(self._on_steady_window_size_requested)
        self.doe_widget.case_selected.connect(self.load_case_async)
        self.media_btn.clicked.connect(self.open_media_worksheet)
        self.media_view_act.triggered.connect(self.open_media_worksheet)
        self.media_scrubber.frame_scrubbed.connect(self._on_media_frame_scrubbed)

    # ------------------------------------------------------------------
    # Case Loading (Background QThreadPool + Synchronous Add)
    # ------------------------------------------------------------------

    def load_case_async(self, path: Union[str, Path]) -> CaseLoadWorker:
        """Load a local/network case directory in `QThreadPool` without blocking UI."""
        worker = CaseLoadWorker(path, cache_manager=self.cache_manager)
        self._active_workers.append(worker)
        self._loading_progress.setVisible(True)
        self.statusBar().showMessage(f"Loading {Path(path).name}…")
        worker.signals.progress.connect(self.statusBar().showMessage)
        worker.signals.loaded.connect(self._on_worker_loaded)
        worker.signals.failed.connect(self._on_worker_failed)
        QThreadPool.globalInstance().start(worker)
        return worker

    def _on_worker_loaded(self, path: str, run: TelemetryRun) -> None:
        self._active_workers = [w for w in self._active_workers if w.path != path]
        if not self._active_workers:
            self._loading_progress.setVisible(False)
        pending_cfg = self._pending_case_configs.pop(path, None)
        if pending_cfg is not None:
            self.add_run(
                run,
                color=pending_cfg.color,
                visible=pending_cfg.visible,
                source_unit_overrides=pending_cfg.source_unit_overrides,
                display_unit_overrides=pending_cfg.display_unit_overrides,
                line_style=pending_cfg.line_style,
                marker=pending_cfg.marker,
                csv_import_config=pending_cfg.csv_import_config,
                transform=pending_cfg.transform,
                allow_tab_switch=False,
            )
        else:
            self.add_run(run)
        self.statusBar().showMessage(f"Loaded {run.name}")
        self.case_loaded.emit(run.run_id)

    def _on_worker_failed(self, path: str, error_msg: str) -> None:
        self._active_workers = [w for w in self._active_workers if w.path != path]
        if not self._active_workers:
            self._loading_progress.setVisible(False)
        self._pending_case_configs.pop(path, None)
        self.statusBar().showMessage(f"Failed to load {Path(path).name}: {error_msg}")
        self.case_load_failed.emit(path, error_msg)

    def add_run(
        self,
        run: TelemetryRun,
        *,
        color: Optional[str] = None,
        visible: bool = True,
        source_unit_overrides: Optional[Dict[str, str]] = None,
        display_unit_overrides: Optional[Dict[str, str]] = None,
        line_style: Optional[str] = None,
        marker: Optional[str] = None,
        csv_import_config: Optional[Dict[str, object]] = None,
        transform: Optional[Dict[str, object]] = None,
        allow_tab_switch: bool = True,
    ) -> CaseConfig:
        """Register an already-loaded `TelemetryRun` in the workspace and refresh UI."""
        if source_unit_overrides:
            for ch_key, src_unit in source_unit_overrides.items():
                ch = run.get_channel(ch_key)
                if ch is not None:
                    ch.override_source_unit(src_unit)

        if self.workspace.unit_preset and self.workspace.unit_preset != "SI Base":
            run.apply_unit_preset(self.workspace.unit_preset)

        if display_unit_overrides:
            for ch_key, disp_unit in display_unit_overrides.items():
                ch = run.get_channel(ch_key)
                if ch is not None:
                    try:
                        ch.set_display_unit(disp_unit)
                    except ValueError:
                        pass

        if transform is not None:
            run.transform = RunTransform.from_dict(transform)

        self.runs[run.run_id] = run

        existing = next((c for c in self.workspace.cases if c.run_id == run.run_id), None)
        if existing is None:
            assigned_color = color or TRACE_COLORS[len(self.workspace.cases) % len(TRACE_COLORS)]
            existing = CaseConfig(
                run_id=run.run_id,
                name=run.name,
                source_path=run.source_path,
                color=assigned_color,
                visible=visible,
                source_unit_overrides=dict(source_unit_overrides or {}),
                display_unit_overrides=dict(display_unit_overrides or {}),
                line_style=line_style,
                marker=marker,
                csv_import_config=dict(csv_import_config) if csv_import_config is not None else None,
                transform=dict(transform) if transform is not None else None,
            )
            self.workspace.cases.append(existing)
        else:
            if color is not None:
                existing.color = color
            if line_style is not None:
                existing.line_style = line_style
            if marker is not None:
                existing.marker = marker
            if csv_import_config is not None:
                existing.csv_import_config = dict(csv_import_config)
            if transform is not None:
                existing.transform = dict(transform)
            existing.visible = visible

        if self.workspace.baseline_run_id is None:
            self.workspace.baseline_run_id = run.run_id

        # Evaluate any workspace math channels on the newly added run
        self._evaluate_math_on_run(run)

        # Mixed-mode protection: keep Cyclic, Steady, and Transient on separate worksheets
        self._ensure_worksheet_for_mode(run, allow_tab_switch=allow_tab_switch)

        self._rebuild_case_tree()
        self._rebuild_channel_tree()
        self._refresh_plot_data()
        self.media_scrubber.set_runs_async(self.runs)
        return existing

    def update_run_live(self, run: TelemetryRun) -> None:
        """Update an already-loaded run in-place without resetting zoom, channels, or cursors."""
        existing_cfg = next((c for c in self.workspace.cases if c.run_id == run.run_id), None)
        if existing_cfg is None or run.run_id not in self.runs:
            self.add_run(run)
            return

        if existing_cfg.source_unit_overrides:
            for ch_key, src_unit in existing_cfg.source_unit_overrides.items():
                ch = run.get_channel(ch_key)
                if ch is not None:
                    ch.override_source_unit(src_unit)

        if self.workspace.unit_preset and self.workspace.unit_preset != "SI Base":
            run.apply_unit_preset(self.workspace.unit_preset)

        if existing_cfg.display_unit_overrides:
            for ch_key, disp_unit in existing_cfg.display_unit_overrides.items():
                ch = run.get_channel(ch_key)
                if ch is not None:
                    try:
                        ch.set_display_unit(disp_unit)
                    except ValueError:
                        pass

        if existing_cfg.transform is not None:
            run.transform = RunTransform.from_dict(existing_cfg.transform)

        self.runs[run.run_id] = run
        self._evaluate_math_on_run(run)

        self._rebuild_channel_tree()
        mode_runs, mode_cases = self._active_mode_data()
        self.plot_stack.update_runs_live(mode_runs, mode_cases, self.workspace.baseline_run_id)
        self._refresh_physics_and_diff()
        self._refresh_cursor_table()
        self.media_scrubber.set_runs_async(self.runs)

    def _evaluate_math_on_run(
        self,
        run: TelemetryRun,
        changed: Optional[str] = None,
    ) -> Dict[str, str]:
        """Rebuild the math channels of `run`; return `{channel: error}` for those that failed.

        Units picked in the session are kept, except on the `changed` channel.
        """
        previous = {
            name: run.channels.pop(name)
            for name in [n for n, ch in run.channels.items() if ch.group == "math"]
        }
        cfg = next((c for c in self.workspace.cases if c.run_id == run.run_id), None)
        errors: Dict[str, str] = {}
        for spec in math_channels_for_run(self.workspace.math_channels, run.run_id):
            name = spec.channel_name
            try:
                ch = evaluate_math_channel(run, spec)
            except (KeyError, ValueError) as exc:
                errors[name] = str(exc.args[0]) if exc.args else str(exc)
                continue
            old = previous.get(name)
            if old is not None and name != changed:
                if cfg is not None and name in cfg.source_unit_overrides:
                    ch.override_source_unit(cfg.source_unit_overrides[name])
                if old.dimension == ch.dimension:
                    ch.set_display_unit(old.display_unit)
            run.channels[name] = ch
        return errors

    def _ensure_worksheet_for_mode(
        self,
        run: TelemetryRun,
        *,
        allow_tab_switch: bool = True,
    ) -> None:
        if not self.workspace.worksheets:
            return
        ws = self.workspace.worksheets[self.workspace.active_worksheet_index]
        if ws.run_mode is None:
            ws.run_mode = run.run_mode
            if run.run_mode == "steady":
                ws.x_mode = "iteration"
                self._init_steady_window_if_needed(ws, run)
            elif run.run_mode == "transient" and ws.x_mode in (
                "crank_angle",
                "unwrapped_theta",
                "cycle_fold",
            ):
                ws.x_mode = "time"
            self._sync_mode_ui()
            return

        if ws.run_mode == run.run_mode:
            if run.run_mode == "steady" and ws.convergence_window is None:
                self._init_steady_window_if_needed(ws, run)
            return

        # Find an existing worksheet matching `run.run_mode`
        for idx, cand in enumerate(self.workspace.worksheets):
            if cand.run_mode == run.run_mode:
                if allow_tab_switch:
                    self.worksheet_tabs.setCurrentIndex(idx)
                return

        # Create a dedicated worksheet tab for this mode
        mode_titles = {
            "steady": "Steady Stack",
            "cyclic": "Cyclic",
            "transient": "Transient",
        }
        title = mode_titles.get(run.run_mode, run.run_mode.title())
        if allow_tab_switch:
            new_idx = self.add_worksheet(title)
            new_ws = self.workspace.worksheets[new_idx]
            new_ws.run_mode = run.run_mode
            if run.run_mode == "steady":
                new_ws.x_mode = "iteration"
                self._init_steady_window_if_needed(new_ws, run)
            elif run.run_mode == "transient":
                new_ws.x_mode = "time"
            self._load_active_worksheet()
        else:
            new_ws = WorksheetConfig(
                name=title,
                x_mode="iteration" if run.run_mode == "steady" else ("time" if run.run_mode == "transient" else "crank_angle"),
                panes=[PlotPaneConfig(), PlotPaneConfig(), PlotPaneConfig()],
                run_mode=run.run_mode,
            )
            if run.run_mode == "steady":
                self._init_steady_window_if_needed(new_ws, run)
            self.workspace.worksheets.append(new_ws)
            self.worksheet_tabs.blockSignals(True)
            self.worksheet_tabs.addTab(new_ws.name)
            self.worksheet_tabs.blockSignals(False)

    def _init_steady_window_if_needed(self, ws: WorksheetConfig, run: TelemetryRun) -> None:
        if ws.convergence_window is not None:
            return
        iter_min, iter_max = steady_iteration_bounds(run)
        if iter_max > iter_min:
            n_win = self.steady_widget.window_spin.value()
            ws.convergence_window = (float(max(iter_min, iter_max - n_win)), float(iter_max))

    # ------------------------------------------------------------------
    # Left Dock: Case & Channel Tree
    # ------------------------------------------------------------------

    def _rebuild_case_tree(self) -> None:
        self.case_tree.clear()
        for btn in list(self.baseline_group.buttons()):
            self.baseline_group.removeButton(btn)

        for cfg in self.workspace.cases:
            item = QTreeWidgetItem(self.case_tree)
            item.setText(3, cfg.name)
            item.setData(3, Qt.UserRole, cfg.run_id)

            vis_cb = QCheckBox(self.case_tree)
            vis_cb.setChecked(cfg.visible)
            vis_cb.toggled.connect(lambda checked, rid=cfg.run_id: self._on_case_visibility(rid, checked))
            self.case_tree.setItemWidget(item, 0, vis_cb)

            col_btn = QPushButton(self.case_tree)
            col_btn.setFixedSize(22, 16)
            col_btn.setStyleSheet(f"background-color: {cfg.color}; border: 1px solid #3B4252;")
            col_btn.clicked.connect(lambda _=False, rid=cfg.run_id: self._on_pick_case_color(rid))
            self.case_tree.setItemWidget(item, 1, col_btn)

            base_rb = QRadioButton(self.case_tree)
            base_rb.setChecked(cfg.run_id == self.workspace.baseline_run_id)
            base_rb.toggled.connect(lambda checked, rid=cfg.run_id: self._on_baseline_selected(rid, checked))
            self.baseline_group.addButton(base_rb)
            self.case_tree.setItemWidget(item, 2, base_rb)

    def _show_case_context_menu(self, pos) -> None:
        item = self.case_tree.itemAt(pos)
        if item is None:
            return
        run_id = item.data(3, Qt.UserRole)
        if not run_id:
            return

        menu = QMenu(self)
        col_act = QAction("Set Case Color…", menu)
        col_act.triggered.connect(lambda _=False, rid=run_id: self._on_pick_case_color(rid))
        menu.addAction(col_act)

        base_act = QAction("Set as Baseline", menu)
        base_act.triggered.connect(lambda _=False, rid=run_id: self._on_baseline_selected(rid, True))
        menu.addAction(base_act)

        run = self.runs.get(run_id)
        if run is not None:
            menu.addSeparator()
            inv_y_act = QAction("Invert Y Sign (-Y)", menu)
            inv_y_act.setCheckable(True)
            inv_y_act.setChecked(run.transform.y_scale < 0.0)
            inv_y_act.toggled.connect(lambda checked, rid=run_id: self._toggle_invert_y(rid, checked))
            menu.addAction(inv_y_act)

            inv_x_act = QAction("Reverse X Direction", menu)
            inv_x_act.setCheckable(True)
            inv_x_act.setChecked(run.transform.invert_x)
            inv_x_act.toggled.connect(lambda checked, rid=run_id: self._toggle_invert_x(rid, checked))
            menu.addAction(inv_x_act)

        menu.addSeparator()

        mot_one_act = QAction("Set Motion File (This Case)…", menu)
        mot_one_act.triggered.connect(lambda _=False, rid=run_id: self._set_motion_file(rid))
        menu.addAction(mot_one_act)

        mot_all_act = QAction("Set Motion File (All Cases)…", menu)
        mot_all_act.triggered.connect(lambda _=False: self._set_motion_file(None))
        menu.addAction(mot_all_act)

        mot_rst_act = QAction("Reset Motion File", menu)
        mot_rst_act.triggered.connect(lambda _=False, rid=run_id: self._reset_motion_file(rid))
        menu.addAction(mot_rst_act)

        menu.addSeparator()

        rm_act = QAction("Remove Case", menu)
        rm_act.triggered.connect(lambda _=False, rid=run_id: self._remove_case(rid))
        menu.addAction(rm_act)

        menu.exec(self.case_tree.viewport().mapToGlobal(pos))

    def _toggle_invert_y(self, run_id: str, inverted: bool) -> None:
        run = self.runs.get(run_id)
        if run is None:
            return
        mag = abs(run.transform.y_scale) or 1.0
        run.transform.y_scale = -mag if inverted else mag
        cfg = next((c for c in self.workspace.cases if c.run_id == run_id), None)
        if cfg is not None:
            cfg.transform = run.transform.to_dict()
        self._refresh_plot_data(preserve_view=True)

    def _toggle_invert_x(self, run_id: str, inverted: bool) -> None:
        run = self.runs.get(run_id)
        if run is None:
            return
        run.transform.invert_x = bool(inverted)
        cfg = next((c for c in self.workspace.cases if c.run_id == run_id), None)
        if cfg is not None:
            cfg.transform = run.transform.to_dict()
        self._refresh_plot_data(preserve_view=True)

    def _set_motion_file(self, run_id: Optional[str]) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Select Motion CSV File",
            "",
            "CSV Files (*.csv);;All Files (*)",
        )
        if not path:
            return
        targets = (
            [c for c in self.workspace.cases if c.run_id == run_id]
            if run_id is not None
            else list(self.workspace.cases)
        )
        for cfg in targets:
            cfg.motion_file_override = path
            run = self.runs.get(cfg.run_id)
            if run is not None:
                apply_motion_file_to_run(run, path)
        self._rebuild_channel_tree()
        self._refresh_plot_data()

    def _reset_motion_file(self, run_id: str) -> None:
        for cfg in self.workspace.cases:
            if cfg.run_id == run_id:
                cfg.motion_file_override = None
                run = self.runs.get(cfg.run_id)
                if run is not None:
                    apply_motion_file_to_run(run, None)
                break
        self._rebuild_channel_tree()
        self._refresh_plot_data()

    def _remove_case(self, run_id: str) -> None:
        self.runs.pop(run_id, None)
        self.workspace.cases = [c for c in self.workspace.cases if c.run_id != run_id]
        if self.workspace.baseline_run_id == run_id:
            self.workspace.baseline_run_id = (
                self.workspace.cases[0].run_id if self.workspace.cases else None
            )
        self._rebuild_case_tree()
        self._rebuild_channel_tree()
        self._refresh_plot_data()
        self.media_scrubber.set_runs_async(self.runs)

    @staticmethod
    def _make_case_dots_icon(colors: List[str]) -> QIcon:
        """Render a compact horizontal row of colored dots for the cases providing a channel."""
        n = min(len(colors), 6)
        if n == 0:
            return QIcon()
        dot_d = 8
        gap = 3
        w = n * dot_d + (n - 1) * gap + 2
        h = 12
        pix = QPixmap(w, h)
        pix.fill(Qt.transparent)
        painter = QPainter(pix)
        painter.setRenderHint(QPainter.Antialiasing, True)
        painter.setPen(Qt.NoPen)
        y = (h - dot_d) // 2
        for idx in range(n):
            painter.setBrush(QColor(colors[idx]))
            painter.drawEllipse(1 + idx * (dot_d + gap), y, dot_d, dot_d)
        painter.end()
        return QIcon(pix)

    def _rebuild_channel_tree(self) -> None:
        self.channel_tree.clear()
        filter_text = self.channel_search.text().strip().lower()

        grouped: Dict[str, Dict[str, ChannelSeries]] = {}
        ch_cases: Dict[str, Dict[str, List[CaseConfig]]] = {}
        loaded_count = 0
        for cfg in self.workspace.cases:
            run = self.runs.get(cfg.run_id)
            if run is None:
                continue
            loaded_count += 1
            for grp, ch_names in run.channel_groups().items():
                bucket = grouped.setdefault(grp, {})
                case_bucket = ch_cases.setdefault(grp, {})
                for ch_name in ch_names:
                    if ch_name not in bucket:
                        bucket[ch_name] = run.channels[ch_name]
                    case_bucket.setdefault(ch_name, []).append(cfg)

        for grp in sorted(grouped):
            parent_item = QTreeWidgetItem([grp, "", ""])
            has_match = False
            for ch_name in sorted(grouped[grp]):
                if filter_text and filter_text not in ch_name.lower() and filter_text not in grp.lower():
                    continue
                ch = grouped[grp][ch_name]
                cases_for_ch = ch_cases[grp].get(ch_name, [])
                unit_label = ch.display_unit if ch.unit_verified else f"{ch.display_unit} (unverified)"
                if len(cases_for_ch) == 1:
                    cases_label = cases_for_ch[0].name
                elif loaded_count > 1 and len(cases_for_ch) == loaded_count:
                    cases_label = f"All ({loaded_count})"
                else:
                    cases_label = f"{len(cases_for_ch)}/{loaded_count}"
                child = QTreeWidgetItem(parent_item, [ch_name, unit_label, cases_label])
                child.setData(0, Qt.UserRole, ch_name)
                if cases_for_ch:
                    child.setIcon(2, self._make_case_dots_icon([c.color for c in cases_for_ch]))
                    cases_tip = "Cases: " + ", ".join(c.name for c in cases_for_ch)
                    child.setToolTip(0, cases_tip)
                    child.setToolTip(2, cases_tip)
                if not ch.unit_verified:
                    child.setForeground(1, QColor(ACCENT_AMBER))
                    child.setToolTip(
                        1,
                        "Unit inferred via fallback (unverified). Right-click to override Source Unit.",
                    )
                has_match = True
            if has_match:
                self.channel_tree.addTopLevelItem(parent_item)
                parent_item.setExpanded(True)

    def _on_case_visibility(self, run_id: str, visible: bool) -> None:
        for cfg in self.workspace.cases:
            if cfg.run_id == run_id:
                cfg.visible = visible
                break
        self._refresh_plot_data()

    def _on_pick_case_color(self, run_id: str) -> None:
        cfg = next((c for c in self.workspace.cases if c.run_id == run_id), None)
        if cfg is None:
            return
        picked = QColorDialog.getColor(QColor(cfg.color), self, f"Color for {cfg.name}")
        if picked.isValid():
            cfg.color = picked.name()
            self._rebuild_case_tree()
            self._rebuild_channel_tree()
            self._refresh_plot_data()

    def _on_baseline_selected(self, run_id: str, checked: bool) -> None:
        if checked:
            self.workspace.baseline_run_id = run_id
            self._refresh_plot_data()

    def _on_channel_double_clicked(self, item: QTreeWidgetItem, _col: int) -> None:
        ch_key = item.data(0, Qt.UserRole)
        if not ch_key:
            return
        self.plot_stack.assign_channel(self.plot_stack.focused_pane_index, str(ch_key))
        self._refresh_cursor_table()

    def _on_channel_context_menu(self, pos) -> None:
        item = self.channel_tree.itemAt(pos)
        if item is None:
            return
        ch_key = item.data(0, Qt.UserRole)
        if not ch_key:
            return
        ch_key = str(ch_key)
        sample_ch = self._find_channel_sample(ch_key)
        if sample_ch is None:
            return

        menu = QMenu(self)
        add_menu = menu.addMenu("Add to Pane")
        for idx in range(len(self.plot_stack.panes)):
            act = QAction(f"Pane {idx + 1}", add_menu)
            act.triggered.connect(
                lambda _=False, p=idx, k=ch_key: self.plot_stack.assign_channel(p, k)
            )
            add_menu.addAction(act)

        disp_menu = menu.addMenu("Display Unit")
        for unit_sym in compatible_units(sample_ch.dimension):
            act = QAction(unit_sym, disp_menu)
            act.triggered.connect(
                lambda _=False, k=ch_key, u=unit_sym: self.set_channel_display_unit(k, u)
            )
            disp_menu.addAction(act)

        src_menu = menu.addMenu("Source Unit Override")
        dims: List[str] = [sample_ch.dimension]
        for extra_dim in _FALLBACK_OVERRIDE_DIMENSIONS:
            if extra_dim not in dims:
                dims.append(extra_dim)
        for dim in dims:
            sub = src_menu.addMenu(dim)
            for unit_sym in compatible_units(dim):
                act = QAction(unit_sym, sub)
                act.triggered.connect(
                    lambda _=False, k=ch_key, u=unit_sym: self.override_source_unit(k, u)
                )
                sub.addAction(act)

        math_specs = [m for m in self.workspace.math_channels if m.channel_name == ch_key]
        if math_specs:
            menu.addSeparator()
        for spec in math_specs:
            scope = self._math_scope_label(spec)
            act = QAction(f"Edit Math Channel ({scope})…", menu)
            act.triggered.connect(lambda _=False, m=spec: self._edit_math_channel(m))
            menu.addAction(act)
            act = QAction(f"Delete Math Channel ({scope})", menu)
            act.triggered.connect(lambda _=False, m=spec: self.remove_math_channel(m))
            menu.addAction(act)

        menu.exec(self.channel_tree.mapToGlobal(pos))

    def _find_channel_sample(self, channel_key: str) -> Optional[ChannelSeries]:
        for run in self.runs.values():
            ch = run.get_channel(channel_key)
            if ch is not None:
                return ch
        return None

    # ------------------------------------------------------------------
    # Units, X-Axis, Worksheets & Panes
    # ------------------------------------------------------------------

    def set_unit_preset(self, preset_name: str) -> None:
        """Apply a global display-unit preset across all loaded runs."""
        if preset_name not in UNIT_PRESETS:
            raise ValueError(f"Unknown unit preset: {preset_name!r}")
        self.workspace.unit_preset = preset_name
        for run in self.runs.values():
            run.apply_unit_preset(preset_name)
        for pane in self.plot_stack.panes:
            pane.config.display_units.clear()
        for cfg in self.workspace.cases:
            cfg.display_unit_overrides.clear()

        idx = self.unit_preset_combo.findData(preset_name)
        if idx >= 0 and idx != self.unit_preset_combo.currentIndex():
            self.unit_preset_combo.blockSignals(True)
            self.unit_preset_combo.setCurrentIndex(idx)
            self.unit_preset_combo.blockSignals(False)

        self._rebuild_channel_tree()
        self._refresh_plot_data()

    def set_channel_display_unit(self, channel_key: str, unit: str) -> None:
        """Set display unit for `channel_key` across all loaded runs and configs."""
        for run in self.runs.values():
            ch = run.get_channel(channel_key)
            if ch is not None:
                ch.set_display_unit(unit)
        for cfg in self.workspace.cases:
            cfg.display_unit_overrides[channel_key] = unit
        self._rebuild_channel_tree()
        self._refresh_plot_data()

    def override_source_unit(self, channel_key: str, new_source_unit: str) -> None:
        """Non-destructively re-interpret `channel_key` source unit across loaded runs."""
        new_dim: Optional[str] = None
        for run in self.runs.values():
            ch = run.get_channel(channel_key)
            if ch is not None:
                ch.override_source_unit(new_source_unit)
                new_dim = ch.dimension
        for cfg in self.workspace.cases:
            cfg.source_unit_overrides[channel_key] = new_source_unit
            if new_dim is not None and channel_key in cfg.display_unit_overrides:
                try:
                    get_unit_def(cfg.display_unit_overrides[channel_key], dimension=new_dim)
                except ValueError:
                    cfg.display_unit_overrides.pop(channel_key, None)
        if new_dim is not None:
            for pane in self.plot_stack.panes:
                if channel_key in pane.config.display_units:
                    try:
                        get_unit_def(pane.config.display_units[channel_key], dimension=new_dim)
                    except ValueError:
                        pane.config.display_units.pop(channel_key, None)
            for ws in self.workspace.worksheets:
                for pane_cfg in ws.panes:
                    if channel_key in pane_cfg.display_units:
                        try:
                            get_unit_def(pane_cfg.display_units[channel_key], dimension=new_dim)
                        except ValueError:
                            pane_cfg.display_units.pop(channel_key, None)
        self._rebuild_channel_tree()
        self._refresh_plot_data()

    def set_x_mode(self, x_mode: str) -> None:
        """Switch X-axis mode on the active worksheet and re-render."""
        if x_mode not in VALID_X_MODES:
            raise ValueError(f"Unsupported x_mode {x_mode!r}")
        ws = self.workspace.worksheets[self.workspace.active_worksheet_index]
        ws.x_mode = x_mode
        idx = self.x_mode_combo.findData(x_mode)
        if idx >= 0 and idx != self.x_mode_combo.currentIndex():
            self.x_mode_combo.blockSignals(True)
            self.x_mode_combo.setCurrentIndex(idx)
            self.x_mode_combo.blockSignals(False)
        self.plot_stack.set_x_mode(x_mode, ws.cycle_filter)
        self._refresh_cursor_table()

    def _on_x_mode_changed(self, idx: int) -> None:
        mode = self.x_mode_combo.itemData(idx)
        if mode:
            self.set_x_mode(str(mode))

    def _on_unit_preset_changed(self, idx: int) -> None:
        preset = self.unit_preset_combo.itemData(idx)
        if preset:
            self.set_unit_preset(str(preset))

    def _on_display_unit_changed(self, _pane_idx: int, _ch_key: str, _unit: str) -> None:
        self._refresh_cursor_table()

    def _on_add_pane(self) -> None:
        self.plot_stack.add_pane()
        self._refresh_cursor_table()

    def _on_remove_pane(self) -> None:
        if self.plot_stack.remove_pane():
            self._refresh_cursor_table()

    def _on_annotation_requested(self, x_val: float, pane_index: object) -> None:
        text, ok = QInputDialog.getText(
            self, "Add Annotation", f"Annotation at X = {format_value(x_val)}:"
        )
        if ok and text.strip():
            ws = self.workspace.worksheets[self.workspace.active_worksheet_index]
            ann = AnnotationItem(
                x_value=float(x_val),
                x_mode=ws.x_mode,
                text=text.strip(),
                pane_index=pane_index if isinstance(pane_index, int) else None,
            )
            self.plot_stack.add_annotation(ann)

    def _on_add_annotation_clicked(self) -> None:
        x_val = self.plot_stack.cursor_a_x if self.plot_stack.cursor_a_x is not None else 0.0
        self._on_annotation_requested(x_val, None)

    def _save_active_worksheet_state(self) -> None:
        if not self.workspace.worksheets:
            return
        idx = max(0, min(self.workspace.active_worksheet_index, len(self.workspace.worksheets) - 1))
        ws = self.workspace.worksheets[idx]
        if ws.view_type == "media":
            return
        ws.panes = self.plot_stack.export_pane_configs()
        ws.annotations = self.plot_stack.export_annotations()
        ws.cursor_a_x = self.plot_stack.cursor_a_x
        ws.cursor_b_x = self.plot_stack.cursor_b_x

    def _load_active_worksheet(self) -> None:
        idx = max(0, min(self.workspace.active_worksheet_index, len(self.workspace.worksheets) - 1))
        self.workspace.active_worksheet_index = idx
        ws = self.workspace.worksheets[idx]

        if ws.view_type == "media":
            self.central_stack.setCurrentWidget(self.media_scrubber)
            self.fit_view_btn.setEnabled(False)
            return

        self.central_stack.setCurrentWidget(self.plot_stack)
        self.fit_view_btn.setEnabled(True)

        if ws.run_mode == "steady":
            ws.x_mode = "iteration"

        combo_idx = self.x_mode_combo.findData(ws.x_mode)
        if combo_idx >= 0:
            self.x_mode_combo.blockSignals(True)
            self.x_mode_combo.setCurrentIndex(combo_idx)
            self.x_mode_combo.blockSignals(False)

        mode_runs, mode_cases = self._active_mode_data()
        self.plot_stack.set_data(mode_runs, mode_cases, self.workspace.baseline_run_id)
        self.plot_stack.load_worksheet(ws)
        self._sync_mode_ui()
        self._refresh_physics_and_diff()
        self._refresh_cursor_table()

    def add_worksheet(self, name: Optional[str] = None) -> int:
        """Add a new worksheet tab and switch to it."""
        self._save_active_worksheet_state()
        ws_name = name or f"Worksheet {len(self.workspace.worksheets) + 1}"
        ws = WorksheetConfig(
            name=ws_name,
            panes=[PlotPaneConfig(), PlotPaneConfig(), PlotPaneConfig()],
        )
        self.workspace.worksheets.append(ws)
        new_idx = self.worksheet_tabs.addTab(ws.name)
        self.worksheet_tabs.setCurrentIndex(new_idx)
        return new_idx

    def rename_worksheet(self, idx: int) -> None:
        """Prompt to rename the worksheet tab at `idx`."""
        if idx < 0 or idx >= len(self.workspace.worksheets):
            return
        ws = self.workspace.worksheets[idx]
        new_name, ok = QInputDialog.getText(
            self,
            "Rename Worksheet",
            "Worksheet name:",
            text=ws.name,
        )
        new_name = new_name.strip()
        if ok and new_name:
            ws.name = new_name
            self.worksheet_tabs.setTabText(idx, new_name)

    def _show_worksheet_tab_context_menu(self, pos) -> None:
        idx = self.worksheet_tabs.tabAt(pos)
        if idx < 0 or idx >= len(self.workspace.worksheets):
            return
        menu = QMenu(self)
        rename_act = QAction("Rename Worksheet…", menu)
        rename_act.triggered.connect(lambda _=False, i=idx: self.rename_worksheet(i))
        menu.addAction(rename_act)
        pop_act = QAction("Pop Out to Window", menu)
        pop_act.triggered.connect(lambda _=False, i=idx: self.pop_out_worksheet(i))
        menu.addAction(pop_act)
        if len(self.workspace.worksheets) > 1:
            close_act = QAction("Close Worksheet", menu)
            close_act.triggered.connect(lambda _=False, i=idx: self.close_worksheet(i))
            menu.addAction(close_act)
        menu.exec(self.worksheet_tabs.mapToGlobal(pos))

    def _mode_data_for_ws(
        self, ws: WorksheetConfig
    ) -> tuple[Dict[str, TelemetryRun], List[CaseConfig]]:
        if ws.run_mode is None:
            return dict(self.runs), list(self.workspace.cases)
        cases = [
            c for c in self.workspace.cases
            if (r := self.runs.get(c.run_id)) is not None and r.run_mode == ws.run_mode
        ]
        runs = {c.run_id: self.runs[c.run_id] for c in cases if c.run_id in self.runs}
        return runs, cases

    def pop_out_worksheet(self, idx: Optional[int] = None) -> Optional[_DetachedWorksheetWindow]:
        """Detach the worksheet at `idx` (or active tab) into its own top-level window."""
        if idx is None:
            idx = self.workspace.active_worksheet_index
        if idx < 0 or idx >= len(self.workspace.worksheets):
            return None

        self._save_active_worksheet_state()

        # Ensure the main window keeps at least one docked worksheet tab.
        if len(self.workspace.worksheets) <= 1:
            blank = WorksheetConfig(
                name=f"Worksheet {len(self.workspace.worksheets) + 1}",
                panes=[PlotPaneConfig(), PlotPaneConfig(), PlotPaneConfig()],
            )
            self.workspace.worksheets.append(blank)
            self.worksheet_tabs.blockSignals(True)
            self.worksheet_tabs.addTab(blank.name)
            self.worksheet_tabs.blockSignals(False)

        active_idx = self.workspace.active_worksheet_index
        ws = self.workspace.worksheets.pop(idx)
        if idx < active_idx:
            new_active = active_idx - 1
        elif idx == active_idx:
            new_active = min(idx, len(self.workspace.worksheets) - 1)
        else:
            new_active = active_idx

        self.workspace.active_worksheet_index = new_active
        self.worksheet_tabs.blockSignals(True)
        self.worksheet_tabs.removeTab(idx)
        self.worksheet_tabs.setCurrentIndex(new_active)
        self.worksheet_tabs.blockSignals(False)

        if ws.view_type == "media":
            self.central_stack.removeWidget(self.media_scrubber)
            win = _DetachedWorksheetWindow(ws, self.media_scrubber, self._redock_worksheet)
        else:
            stack = PlotStackWidget(initial_panes=max(2, len(ws.panes)), parent=None)
            stack.set_all_overlay_visibility(self.workspace.overlay_visibility)
            mode_runs, mode_cases = self._mode_data_for_ws(ws)
            stack.set_data(mode_runs, mode_cases, self.workspace.baseline_run_id)
            stack.load_worksheet(ws)
            stack.cursor_a_changed.connect(
                lambda x, src=stack: self._on_detached_cursor_a(src, x)
            )
            stack.cursor_b_changed.connect(
                lambda x, src=stack: self._on_detached_cursor_b(src, x)
            )
            win = _DetachedWorksheetWindow(ws, stack, self._redock_worksheet, plot_stack=stack)

        self._detached_windows.append(win)
        self._load_active_worksheet()
        win.show()
        win.raise_()
        win.activateWindow()
        return win

    def _redock_worksheet(self, win: _DetachedWorksheetWindow) -> None:
        """Re-attach a closed floating worksheet window back into the main tab bar."""
        if win in self._detached_windows:
            self._detached_windows.remove(win)
        ws = win.ws
        if ws.view_type == "media":
            win.takeCentralWidget()
            self.central_stack.addWidget(self.media_scrubber)
        elif win.plot_stack is not None:
            ws.panes = win.plot_stack.export_pane_configs()
            ws.annotations = win.plot_stack.export_annotations()
            ws.cursor_a_x = win.plot_stack.cursor_a_x
            ws.cursor_b_x = win.plot_stack.cursor_b_x
            win.plot_stack.close_cleanup()

        self._save_active_worksheet_state()
        self.workspace.worksheets.append(ws)
        new_idx = self.worksheet_tabs.addTab(ws.name)
        self.worksheet_tabs.setCurrentIndex(new_idx)

    def _on_detached_cursor_a(self, source: PlotStackWidget, x: Optional[float]) -> None:
        if self._syncing_detached_cursor:
            return
        self._syncing_detached_cursor = True
        try:
            self.plot_stack.set_cursor_a(x)
            for win in self._detached_windows:
                if win.plot_stack is not None and win.plot_stack is not source:
                    win.plot_stack.set_cursor_a(x)
        finally:
            self._syncing_detached_cursor = False

    def _on_detached_cursor_b(self, source: PlotStackWidget, x: Optional[float]) -> None:
        if self._syncing_detached_cursor:
            return
        self._syncing_detached_cursor = True
        try:
            self.plot_stack.set_cursor_b(x)
            for win in self._detached_windows:
                if win.plot_stack is not None and win.plot_stack is not source:
                    win.plot_stack.set_cursor_b(x)
        finally:
            self._syncing_detached_cursor = False

    def close_worksheet(self, idx: int) -> None:
        """Close the worksheet tab at `idx`, keeping at least one worksheet."""
        if len(self.workspace.worksheets) <= 1:
            return
        if idx < 0 or idx >= len(self.workspace.worksheets):
            return

        active_idx = self.workspace.active_worksheet_index
        if idx != active_idx:
            self._save_active_worksheet_state()

        self.workspace.worksheets.pop(idx)
        if idx < active_idx:
            new_active = active_idx - 1
        elif idx == active_idx:
            new_active = min(idx, len(self.workspace.worksheets) - 1)
        else:
            new_active = active_idx

        self.workspace.active_worksheet_index = new_active
        self.worksheet_tabs.blockSignals(True)
        self.worksheet_tabs.removeTab(idx)
        self.worksheet_tabs.setCurrentIndex(new_active)
        self.worksheet_tabs.blockSignals(False)

        if idx == active_idx:
            self._load_active_worksheet()

    def _on_worksheet_tab_changed(self, new_idx: int) -> None:
        if new_idx < 0 or new_idx >= len(self.workspace.worksheets):
            return
        if new_idx != self.workspace.active_worksheet_index:
            self._save_active_worksheet_state()
            self.workspace.active_worksheet_index = new_idx
            self._load_active_worksheet()

    def _active_mode_data(self) -> tuple[Dict[str, TelemetryRun], List[CaseConfig]]:
        ws = self.workspace.worksheets[self.workspace.active_worksheet_index]
        if ws.run_mode is None:
            return self.runs, self.workspace.cases
        filtered_runs = {
            rid: r for rid, r in self.runs.items() if r.run_mode == ws.run_mode
        }
        filtered_cases = [
            cfg for cfg in self.workspace.cases if cfg.run_id in filtered_runs
        ]
        return filtered_runs, filtered_cases

    def _sync_mode_ui(self) -> None:
        ws = self.workspace.worksheets[self.workspace.active_worksheet_index]
        mode = ws.run_mode
        if mode == "steady":
            ws.x_mode = "iteration"
            self.x_mode_combo.setEnabled(False)
            it_idx = self.x_mode_combo.findData("iteration")
            if it_idx >= 0 and self.x_mode_combo.currentIndex() != it_idx:
                self.x_mode_combo.blockSignals(True)
                self.x_mode_combo.setCurrentIndex(it_idx)
                self.x_mode_combo.blockSignals(False)
            if self.plot_stack._x_mode != "iteration":
                self.plot_stack.set_x_mode("iteration", ws.cycle_filter)
            self.physics_stack.setCurrentWidget(self.steady_widget)
            if ws.convergence_window is None:
                for cfg in self.workspace.cases:
                    r = self.runs.get(cfg.run_id)
                    if r is not None and r.run_mode == "steady":
                        self._init_steady_window_if_needed(ws, r)
                        break
            self.plot_stack.set_convergence_window(ws.convergence_window, visible=True)
        else:
            self.x_mode_combo.setEnabled(True)
            combo_idx = self.x_mode_combo.findData(ws.x_mode)
            if combo_idx >= 0 and self.x_mode_combo.currentIndex() != combo_idx:
                self.x_mode_combo.blockSignals(True)
                self.x_mode_combo.setCurrentIndex(combo_idx)
                self.x_mode_combo.blockSignals(False)
            if self.plot_stack._x_mode != ws.x_mode:
                self.plot_stack.set_x_mode(ws.x_mode, ws.cycle_filter)
            self.plot_stack.set_convergence_window(None, visible=False)
            if mode == "transient":
                self.physics_stack.setCurrentWidget(self.transient_notice)
            else:
                self.physics_stack.setCurrentWidget(self.pv_widget)

        focused = self.plot_stack.panes[self.plot_stack.focused_pane_index]
        self.log_y_btn.setChecked(focused.config.y_log)

    def _refresh_physics_and_diff(self) -> None:
        ws = self.workspace.worksheets[self.workspace.active_worksheet_index]
        mode_runs, mode_cases = self._active_mode_data()
        if ws.run_mode == "steady":
            self.steady_widget.set_data(
                mode_runs,
                mode_cases,
                self.workspace.baseline_run_id,
                window_bounds=ws.convergence_window,
            )
        elif ws.run_mode in ("cyclic", None):
            self.pv_widget.set_data(
                mode_runs,
                mode_cases,
                self.workspace.baseline_run_id,
                x_mode=ws.x_mode,
                cycle_filter=ws.cycle_filter,
            )
            self.pv_widget.set_cursor_x(self.plot_stack.cursor_a_x, ws.x_mode)
        self.setup_diff_widget.set_data(self.runs, self.workspace.cases)

    def _refresh_plot_data(self, *, preserve_view: bool = False) -> None:
        mode_runs, mode_cases = self._active_mode_data()
        self.plot_stack.set_data(
            mode_runs,
            mode_cases,
            self.workspace.baseline_run_id,
            preserve_view=preserve_view,
        )
        for win in self._detached_windows:
            if win.plot_stack is not None:
                d_runs, d_cases = self._mode_data_for_ws(win.ws)
                win.plot_stack.set_data(
                    d_runs,
                    d_cases,
                    self.workspace.baseline_run_id,
                    preserve_view=preserve_view,
                )
        self._sync_mode_ui()
        self._refresh_physics_and_diff()
        self._refresh_cursor_table()

    def _on_cursors_updated(self, _x: object) -> None:
        ws = self.workspace.worksheets[self.workspace.active_worksheet_index]
        if not self._syncing_detached_cursor:
            self._syncing_detached_cursor = True
            try:
                for win in self._detached_windows:
                    if win.plot_stack is not None:
                        win.plot_stack.set_cursor_a(self.plot_stack.cursor_a_x)
                        win.plot_stack.set_cursor_b(self.plot_stack.cursor_b_x)
            finally:
                self._syncing_detached_cursor = False
        if ws.run_mode in ("cyclic", None) and not self._syncing_pv_cursor:
            self.pv_widget.set_cursor_x(self.plot_stack.cursor_a_x, ws.x_mode)
        if self.media_scrubber.has_frames() and not self._syncing_media_cursor:
            active_run = self.runs.get(self.workspace.baseline_run_id or "")
            self.media_scrubber.sync_to_cursor(self.plot_stack.cursor_a_x, ws.x_mode, active_run)
        if not self._cursor_table_timer.isActive():
            self._cursor_table_timer.start()

    def _on_pv_theta_hovered(self, x_val: float) -> None:
        ws = self.workspace.worksheets[self.workspace.active_worksheet_index]
        if ws.run_mode not in ("cyclic", None):
            return
        self._syncing_pv_cursor = True
        try:
            self.plot_stack.set_cursor_a(x_val)
            self.pv_widget.set_cursor_x(x_val, ws.x_mode)
        finally:
            self._syncing_pv_cursor = False

    def _on_pv_theta_clicked(self, x_val: float) -> None:
        self.plot_stack.set_cursor_b(x_val)

    def _on_conv_window_changed(self, lo: float, hi: float) -> None:
        ws = self.workspace.worksheets[self.workspace.active_worksheet_index]
        if ws.run_mode != "steady":
            return
        ws.convergence_window = (float(lo), float(hi))
        mode_runs, mode_cases = self._active_mode_data()
        self.steady_widget.set_data(
            mode_runs,
            mode_cases,
            self.workspace.baseline_run_id,
            window_bounds=ws.convergence_window,
        )

    def _on_steady_window_size_requested(self, n_iters: int) -> None:
        ws = self.workspace.worksheets[self.workspace.active_worksheet_index]
        if ws.run_mode != "steady":
            return
        mode_runs, _ = self._active_mode_data()
        bounds = [steady_iteration_bounds(r) for r in mode_runs.values()]
        if not bounds:
            return
        iter_min = min(b[0] for b in bounds)
        iter_max = max(b[1] for b in bounds)
        new_bounds = (float(max(iter_min, iter_max - n_iters)), float(iter_max))
        ws.convergence_window = new_bounds
        self.plot_stack.set_convergence_window(new_bounds, visible=True)

    def _on_log_y_btn_clicked(self, checked: bool) -> None:
        self.plot_stack.set_pane_log_y(self.plot_stack.focused_pane_index, checked)

    def _on_plot_log_y_changed(self, pane_idx: int, enabled: bool) -> None:
        if pane_idx == self.plot_stack.focused_pane_index:
            self.log_y_btn.setChecked(enabled)

    def _on_focused_pane_changed(self, pane_idx: int) -> None:
        if 0 <= pane_idx < len(self.plot_stack.panes):
            self.log_y_btn.setChecked(self.plot_stack.panes[pane_idx].config.y_log)

    def _on_overlay_toggled(self, event_type: str, visible: bool) -> None:
        self.workspace.overlay_visibility[event_type] = bool(visible)
        self.plot_stack.set_overlay_visibility(event_type, visible)

    def add_math_channel(
        self,
        spec: MathChannelSpec,
        replaces: Optional[MathChannelSpec] = None,
    ) -> None:
        """Register `spec` (in place of `replaces` when editing) and evaluate it on its cases."""
        self.workspace.math_channels = merge_math_channel(
            self.workspace.math_channels, spec, replaces
        )
        self._refresh_math_channels(spec.channel_name)

    def remove_math_channel(self, spec: MathChannelSpec) -> None:
        """Delete one math channel definition and update the loaded runs."""
        self.workspace.math_channels = [
            m for m in self.workspace.math_channels if m is not spec
        ]
        self._refresh_math_channels(spec.channel_name)

    def _refresh_math_channels(self, changed: str) -> None:
        # unit overrides of the old definition do not carry over to the new one
        for cfg in self.workspace.cases:
            cfg.source_unit_overrides.pop(changed, None)
            cfg.display_unit_overrides.pop(changed, None)
        skipped: List[str] = []
        for run in self.runs.values():
            error = self._evaluate_math_on_run(run, changed).get(changed)
            if error:
                skipped.append(f"{run.name}: {error}")
        self._rebuild_channel_tree()
        self._refresh_plot_data()
        if skipped:
            self.statusBar().showMessage(f"{changed} skipped for " + "; ".join(skipped))

    def _open_math_channel_dialog(self) -> None:
        dlg = MathChannelDialog(self.runs, self)
        if dlg.exec():
            self.add_math_channel(dlg.build_spec())

    def _edit_math_channel(self, spec: MathChannelSpec) -> None:
        dlg = MathChannelDialog(self.runs, self, spec=spec)
        if dlg.exec():
            self.add_math_channel(dlg.build_spec(), replaces=spec)

    def _math_scope_label(self, spec: MathChannelSpec) -> str:
        if spec.run_ids is None:
            return "all cases"
        names = {c.run_id: c.name for c in self.workspace.cases}
        return ", ".join(names.get(r, r) for r in spec.run_ids)

    def _refresh_cursor_table(self) -> None:
        rows = self.plot_stack.compute_all_cursor_stats()
        self.cursor_table.update_rows(rows)

    # ------------------------------------------------------------------
    # Workspace Save / Load
    # ------------------------------------------------------------------

    def save_workspace(self, path: Union[str, Path]) -> None:
        """Save the current workspace state to a JSON file."""
        self._save_active_worksheet_state()
        self.workspace.save_json(path)

    def load_workspace(self, path: Union[str, Path], *, sync_load: bool = False) -> None:
        """Load a workspace JSON file, restoring cases, tabs, panes, units, and cursors."""
        state = WorkspaceState.load_json(path)
        self.workspace = state
        self.runs.clear()
        self._pending_case_configs.clear()

        self.worksheet_tabs.blockSignals(True)
        while self.worksheet_tabs.count() > 0:
            self.worksheet_tabs.removeTab(0)
        for ws in self.workspace.worksheets:
            self.worksheet_tabs.addTab(ws.name)
        self.worksheet_tabs.setCurrentIndex(self.workspace.active_worksheet_index)
        self.worksheet_tabs.blockSignals(False)

        preset_idx = self.unit_preset_combo.findData(self.workspace.unit_preset)
        if preset_idx >= 0:
            self.unit_preset_combo.blockSignals(True)
            self.unit_preset_combo.setCurrentIndex(preset_idx)
            self.unit_preset_combo.blockSignals(False)

        self.plot_stack.set_all_overlay_visibility(self.workspace.overlay_visibility)
        for ev_key, act in self._overlay_actions.items():
            act.blockSignals(True)
            act.setChecked(self.workspace.overlay_visibility.get(ev_key, True))
            act.blockSignals(False)

        self._load_active_worksheet()

        for cfg in list(self.workspace.cases):
            if not cfg.source_path:
                continue
            if sync_load:
                run, _hit = self.cache_manager.load_or_parse(cfg.source_path)
                self.add_run(
                    run,
                    color=cfg.color,
                    visible=cfg.visible,
                    source_unit_overrides=cfg.source_unit_overrides,
                    display_unit_overrides=cfg.display_unit_overrides,
                    allow_tab_switch=False,
                )
            else:
                self._pending_case_configs[cfg.source_path] = cfg
                self.load_case_async(cfg.source_path)

        self._rebuild_case_tree()
        self._rebuild_channel_tree()

    # ------------------------------------------------------------------
    # Dialog Wrappers
    # ------------------------------------------------------------------

    def _open_case_dialog(self) -> None:
        folder = QFileDialog.getExistingDirectory(self, "Open Case Directory")
        if folder:
            self.load_case_async(folder)

    def import_csv(
        self,
        path: Union[str, Path],
        config: Optional[CsvImportConfig] = None,
    ) -> CaseConfig:
        """Load an external CSV/TSV file with `config` and add it as a comparison run."""
        loader = CsvDataLoader()
        run = loader.load(path, config=config)
        cfg_dict = config.to_dict() if config is not None else None
        line_style = config.line_style if config is not None else "dashed"
        marker = config.marker if config is not None else "o"
        case_cfg = self.add_run(
            run,
            line_style=line_style,
            marker=marker,
            csv_import_config=cfg_dict,
        )
        self.statusBar().showMessage(f"Imported CSV: {run.name} ({len(run.channels)} channels)")
        self.case_loaded.emit(run.run_id)
        return case_cfg

    def _import_csv_dialog(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Import CSV / TSV Telemetry",
            "",
            "CSV / TSV Files (*.csv *.tsv);;All Files (*)",
        )
        if not path:
            return
        try:
            dlg = CsvImportDialog(path, parent=self)
        except Exception as exc:  # pragma: no cover
            QMessageBox.warning(self, "CSV Preview Error", str(exc))
            return
        if dlg.exec() != dlg.DialogCode.Accepted:
            return
        cfg = dlg.get_import_config()
        try:
            self.import_csv(path, config=cfg)
        except Exception as exc:  # pragma: no cover
            QMessageBox.warning(self, "CSV Import Error", str(exc))

    def _save_workspace_dialog(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Save Workspace", "", "Workspace JSON (*.json)"
        )
        if path:
            self.save_workspace(path)

    def _load_workspace_dialog(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Load Workspace", "", "Workspace JSON (*.json)"
        )
        if path:
            try:
                self.load_workspace(path)
            except Exception as exc:  # pragma: no cover
                QMessageBox.warning(self, "Workspace Load Error", str(exc))

    def _open_drive_dialog(self) -> None:
        dlg = DriveBrowserDialog(parent=self)
        dlg.case_synced.connect(self.load_case_async)
        dlg.exec()

    def _open_doe_scan_dialog(self) -> None:
        self.right_tabs.setCurrentWidget(self.doe_widget)
        folder = QFileDialog.getExistingDirectory(self, "Select Job Directory for DOE Scan")
        if folder:
            self.doe_widget.scan_job_async(folder)

    def open_media_worksheet(self) -> int:
        """Switch to an existing Media Scrubber worksheet (or raise if popped out), or create one."""
        for win in self._detached_windows:
            if win.ws.view_type == "media":
                win.show()
                win.raise_()
                win.activateWindow()
                return -1
        for idx, ws in enumerate(self.workspace.worksheets):
            if ws.view_type == "media":
                self.worksheet_tabs.setCurrentIndex(idx)
                return idx
        self._save_active_worksheet_state()
        ws = WorksheetConfig(name="Media Scrubber", view_type="media")
        self.workspace.worksheets.append(ws)
        new_idx = self.worksheet_tabs.addTab(ws.name)
        self.worksheet_tabs.setCurrentIndex(new_idx)
        return new_idx

    def _on_media_frame_scrubbed(self, frame: MediaFrame) -> None:
        ws = self.workspace.worksheets[self.workspace.active_worksheet_index]
        target_x: Optional[float] = None
        if ws.x_mode == "time":
            target_x = frame.timestamp_s
        elif ws.x_mode in ("crank_angle", "cycle_fold", "unwrapped_theta"):
            theta_val = frame.theta_deg
            if theta_val is None and frame.timestamp_s is not None:
                sel_run_id = self.media_scrubber.case_combo.currentData()
                run = self.runs.get(sel_run_id) or self.runs.get(self.workspace.baseline_run_id or "")
                if run is not None:
                    theta_val = map_time_to_theta(run, frame.timestamp_s)
            if theta_val is not None:
                target_x = float(theta_val) % 360.0 if ws.x_mode in ("crank_angle", "cycle_fold") else float(theta_val)
        if target_x is not None:
            self._syncing_media_cursor = True
            try:
                self.plot_stack.set_cursor_a(target_x)
            finally:
                self._syncing_media_cursor = False

    def _open_cluster_monitor_dialog(self) -> None:
        dlg = ClusterMonitorDialog(parent=self)
        dlg.tail_requested.connect(self.start_ssh_tail)
        dlg.exec()

    def _open_live_tail_local_dialog(self) -> None:
        folder = QFileDialog.getExistingDirectory(self, "Select Local Case Directory to Live Tail")
        if folder:
            session = IncrementalTailSession(LocalTailSource(folder))
            self.start_live_tail(session, poll_interval_s=2.0, label=Path(folder).name)

    def start_ssh_tail(self, req: ClusterTailRequest) -> str:
        """Start background SSH/SFTP incremental tailing into a local mirror folder."""
        safe_id = "".join(ch if ch.isalnum() or ch in ("-", "_") else "_" for ch in req.job_id) or "job"
        safe_job = "".join(ch if ch.isalnum() or ch in ("-", "_") else "_" for ch in req.job_name) or safe_id
        mirror_dir = Path.home() / ".cache" / "caseSetup" / "ssh_mirror" / f"{safe_id}_{safe_job}"
        source = SSHTailSource(
            req.host,
            req.remote_case_dir,
            backend=req.backend,
            user=req.user or None,
            control_path=req.control_path,
        )
        session = IncrementalTailSession(source, local_mirror_dir=mirror_dir)
        return self.start_live_tail(
            session,
            poll_interval_s=req.poll_interval_s,
            label=f"{req.host}:{req.job_name}",
        )

    def start_live_tail(
        self,
        session: IncrementalTailSession,
        *,
        poll_interval_s: float = 3.0,
        label: str = "",
    ) -> str:
        """Register an `IncrementalTailSession` and poll it periodically in `QThreadPool`."""
        session_id = uuid.uuid4().hex[:10]
        self._tail_sessions[session_id] = session
        self._tail_cancel_events[session_id] = threading.Event()

        timer = QTimer(self)
        timer.setInterval(max(500, int(poll_interval_s * 1000)))
        timer.timeout.connect(lambda sid=session_id: self._dispatch_tail_poll(sid))
        self._tail_timers[session_id] = timer
        timer.start()

        self.statusBar().showMessage(f"Live tailing {label or session_id}…")
        self._dispatch_tail_poll(session_id, force_parse=True)
        return session_id

    def _dispatch_tail_poll(self, session_id: str, *, force_parse: bool = False) -> None:
        if session_id in self._tail_in_flight:
            return
        session = self._tail_sessions.get(session_id)
        cancel_ev = self._tail_cancel_events.get(session_id)
        if session is None or cancel_ev is None or cancel_ev.is_set():
            return

        self._tail_in_flight.add(session_id)
        worker = _LiveTailPollWorker(session_id, session, cancel_ev, force_parse=force_parse)
        self._tail_workers.append(worker)
        worker.signals.polled.connect(
            lambda sid, run, res, w=worker: self._on_tail_polled(w, sid, run, res)
        )
        worker.signals.failed.connect(
            lambda sid, err, w=worker: self._on_tail_failed(w, sid, err)
        )
        QThreadPool.globalInstance().start(worker)

    def _on_tail_polled(
        self,
        worker: _LiveTailPollWorker,
        session_id: str,
        run: Optional[TelemetryRun],
        poll_result: TailPollResult,
    ) -> None:
        if worker in self._tail_workers:
            self._tail_workers.remove(worker)
        self._tail_in_flight.discard(session_id)

        if run is not None:
            if run.run_id in self.runs:
                self.update_run_live(run)
            else:
                self.add_run(run)
            self.statusBar().showMessage(
                f"Live tail updated {run.name} (+{poll_result.bytes_read} B)"
            )
        elif poll_result.errors:
            self.statusBar().showMessage(f"Live tail warning: {poll_result.errors[0]}")

    def _on_tail_failed(self, worker: _LiveTailPollWorker, session_id: str, error_msg: str) -> None:
        if worker in self._tail_workers:
            self._tail_workers.remove(worker)
        self._tail_in_flight.discard(session_id)
        self.statusBar().showMessage(f"Live tail error ({session_id}): {error_msg}")

    def stop_live_tail(self, session_id: Optional[str] = None) -> None:
        """Stop one (or all) active live-tail sessions cleanly."""
        target_ids = [session_id] if session_id is not None else list(self._tail_sessions.keys())
        for sid in target_ids:
            cancel_ev = self._tail_cancel_events.pop(sid, None)
            if cancel_ev is not None:
                cancel_ev.set()
            timer = self._tail_timers.pop(sid, None)
            if timer is not None:
                timer.stop()
                timer.deleteLater()
            session = self._tail_sessions.pop(sid, None)
            if session is not None:
                session.close()
            self._tail_in_flight.discard(sid)
        if not self._tail_sessions:
            self.statusBar().showMessage("Live tailing stopped.")

    def copy_plot_stack_for_report(self) -> bool:
        """Render active plot stack in white-background light theme and copy to clipboard."""
        img = render_plot_stack_image(self.plot_stack)
        ok = copy_image_to_clipboard(img)
        self.statusBar().showMessage(
            "Copied light-theme plot stack to clipboard." if ok else "Clipboard unavailable."
        )
        return ok

    def copy_pv_for_report(self) -> bool:
        """Render P–V diagram in white-background light theme and copy to clipboard."""
        img = render_pv_image(self.pv_widget)
        ok = copy_image_to_clipboard(img)
        self.statusBar().showMessage(
            "Copied light-theme P–V diagram to clipboard." if ok else "Clipboard unavailable."
        )
        return ok

    def copy_steady_for_report(self) -> bool:
        """Render steady-state balance summary in light theme and copy to clipboard."""
        img = render_steady_summary_image(self.steady_widget)
        ok = copy_image_to_clipboard(img)
        self.statusBar().showMessage(
            "Copied light-theme steady summary to clipboard." if ok else "Clipboard unavailable."
        )
        return ok

    def _export_plot_png_dialog(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Export Plot PNG", "", "PNG Image (*.png)")
        if path:
            out = export_plot_stack_png(self.plot_stack, path)
            self.statusBar().showMessage(f"Exported PNG: {out.name}")

    def _export_plot_svg_dialog(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Export Plot SVG", "", "SVG Vector (*.svg)")
        if path:
            out = export_plot_stack_svg(self.plot_stack, path)
            self.statusBar().showMessage(f"Exported SVG: {out.name}")

    def _export_aligned_csv_dialog(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Export Aligned CSV", "", "CSV (*.csv)")
        if not path:
            return
        ws = self.workspace.worksheets[self.workspace.active_worksheet_index]
        channel_keys: List[str] = []
        display_units: Dict[str, str] = {}
        for pane in self.plot_stack.panes:
            for ch_key in pane.config.channels:
                if ch_key not in channel_keys:
                    channel_keys.append(ch_key)
                if ch_key in pane.config.display_units:
                    display_units[ch_key] = pane.config.display_units[ch_key]
        if not channel_keys:
            for run in self.runs.values():
                for ch_key in run.channels:
                    if ch_key not in channel_keys:
                        channel_keys.append(ch_key)
        mode_runs, mode_cases = self._active_mode_data()
        out = export_aligned_csv(
            path,
            mode_runs,
            mode_cases,
            channel_keys,
            x_mode=ws.x_mode,
            cycle_filter=ws.cycle_filter,
            display_units=display_units,
        )
        self.statusBar().showMessage(f"Exported aligned CSV: {out.name}")

    def _clear_parquet_cache(self) -> None:
        removed = self.cache_manager.clear()
        self.statusBar().showMessage(f"Cleared {removed} cached case(s).")

    # ------------------------------------------------------------------
    # MoTeC Keyboard Navigation & Shutdown
    # ------------------------------------------------------------------

    def keyPressEvent(self, event: QKeyEvent) -> None:
        """Handle MoTeC keyboard navigation shortcuts."""
        focus = QApplication.focusWidget()
        if isinstance(focus, QLineEdit):
            super().keyPressEvent(event)
            return

        key = event.key()
        mods = event.modifiers()

        if key == Qt.Key_Left:
            if mods & Qt.ShiftModifier:
                self.plot_stack.step_cursor(-1, large=bool(mods & Qt.ControlModifier))
            else:
                self.plot_stack.nudge_cursor_sample(-1)
            event.accept()
            return

        if key == Qt.Key_Right:
            if mods & Qt.ShiftModifier:
                self.plot_stack.step_cursor(1, large=bool(mods & Qt.ControlModifier))
            else:
                self.plot_stack.nudge_cursor_sample(1)
            event.accept()
            return

        if key == Qt.Key_Space:
            self.plot_stack.toggle_ref_cursor()
            event.accept()
            return

        if key == Qt.Key_Escape:
            self.plot_stack.clear_cursor_b()
            event.accept()
            return

        if Qt.Key_1 <= key <= Qt.Key_9 and not (mods & (Qt.ControlModifier | Qt.AltModifier)):
            tab_idx = key - Qt.Key_1
            if tab_idx < self.worksheet_tabs.count():
                self.worksheet_tabs.setCurrentIndex(tab_idx)
                event.accept()
                return

        super().keyPressEvent(event)

    def closeEvent(self, event) -> None:
        """Cancel pending workers and wait for thread pool before closing."""
        for win in list(self._detached_windows):
            win.force_close_without_redock()
        self._detached_windows.clear()
        self.stop_live_tail()
        self.media_scrubber.close_cleanup()
        for worker in self._active_workers:
            worker.cancel()
        QThreadPool.globalInstance().waitForDone(5000)
        self.plot_stack.close_cleanup()
        self.pv_widget.close_cleanup()
        self.doe_widget.close_cleanup()
        super().closeEvent(event)


def main(argv: Optional[List[str]] = None) -> int:
    """Launch the MoTeC i2 Pro telemetry GUI."""
    args = list(sys.argv[1:] if argv is None else argv)
    configure_pyqtgraph()
    app = QApplication(sys.argv[:1])
    apply_motec_theme(app)

    window = MainWindow()
    window.show()
    for case_dir in args:
        window.load_case_async(case_dir)
    return app.exec()


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
