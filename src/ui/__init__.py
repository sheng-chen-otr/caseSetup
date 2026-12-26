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

"""Qt / pyqtgraph MoTeC i2 Pro UI components."""

from .cluster_monitor_dialog import ClusterMonitorDialog, ClusterTailRequest
from .cursor_table import CursorStatRow, CursorTableWidget
from .doe_scatter import DOECaseRecord, DOEDataset, DOEScatterWidget, scan_job_directory
from .drive_browser_dialog import DriveBrowserDialog
from .export_utils import (
    export_aligned_csv,
    export_plot_stack_png,
    export_plot_stack_svg,
    render_plot_stack_image,
)
from .main_window import MainWindow
from .math_channel_dialog import MathChannelDialog
from .media_scrubber import (
    MediaFrame,
    MediaScrubberWidget,
    discover_media_panels,
    extract_frame_timestamp,
    match_nearest_frame,
)
from .plot_stack import PlotPaneWidget, PlotStackWidget
from .pv_widget import PVDiagramWidget
from .setup_diff_widget import SetupDiffWidget
from .steady_balance_widget import SteadyBalanceWidget

__all__ = [
    "ClusterMonitorDialog",
    "ClusterTailRequest",
    "CursorStatRow",
    "CursorTableWidget",
    "DOECaseRecord",
    "DOEDataset",
    "DOEScatterWidget",
    "DriveBrowserDialog",
    "MainWindow",
    "MathChannelDialog",
    "MediaFrame",
    "MediaScrubberWidget",
    "PVDiagramWidget",
    "PlotPaneWidget",
    "PlotStackWidget",
    "SetupDiffWidget",
    "SteadyBalanceWidget",
    "discover_media_panels",
    "export_aligned_csv",
    "export_plot_stack_png",
    "export_plot_stack_svg",
    "extract_frame_timestamp",
    "match_nearest_frame",
    "render_plot_stack_image",
    "scan_job_directory",
]