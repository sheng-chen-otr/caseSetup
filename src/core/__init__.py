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

"""Domain models, unit engine, and math utilities (UI-agnostic)."""

from .models import (
    CanonicalAliasMap,
    ChannelSeries,
    RunEvent,
    RunTransform,
    TelemetryRun,
)
from .thermo_math import (
    GAS_CP_PRESETS,
    MathChannelSpec,
    PVLoopResult,
    SetupDiffRow,
    SteadyBalanceResult,
    WindowedStat,
    compute_setup_diff,
    compute_steady_balance,
    compute_windowed_stat,
    convert_delta_value,
    evaluate_math_channel,
    extract_expression_variables,
    extract_pv_loop,
    find_nearest_theta_on_pv,
    infer_math_dimension,
    integrate_pv_work,
    interpolate_pv_state,
    math_channels_for_run,
    merge_math_channel,
    resolve_cycle_frequency,
    resolve_gas_cp,
    sanitize_identifier,
    steady_iteration_bounds,
)
from .units import (
    UNIT_PRESETS,
    compatible_units,
    convert,
    display_to_si,
    infer_unit,
    si_to_display,
)
from .workspace import (
    VALID_X_MODES,
    X_MODE_LABELS,
    AnnotationItem,
    CaseConfig,
    PlotPaneConfig,
    WorksheetConfig,
    WorkspaceState,
    compute_cursor_stats,
    event_x_span,
    extract_xy_segments,
    find_next_sample_x,
    interpolate_at_x,
    map_time_to_theta,
)

__all__ = [
    "AnnotationItem",
    "CanonicalAliasMap",
    "CaseConfig",
    "ChannelSeries",
    "GAS_CP_PRESETS",
    "MathChannelSpec",
    "PVLoopResult",
    "PlotPaneConfig",
    "RunEvent",
    "RunTransform",
    "SetupDiffRow",
    "SteadyBalanceResult",
    "TelemetryRun",
    "UNIT_PRESETS",
    "VALID_X_MODES",
    "WindowedStat",
    "WorksheetConfig",
    "WorkspaceState",
    "X_MODE_LABELS",
    "compatible_units",
    "compute_cursor_stats",
    "compute_setup_diff",
    "compute_steady_balance",
    "compute_windowed_stat",
    "convert",
    "convert_delta_value",
    "display_to_si",
    "evaluate_math_channel",
    "event_x_span",
    "extract_expression_variables",
    "extract_pv_loop",
    "extract_xy_segments",
    "find_nearest_theta_on_pv",
    "find_next_sample_x",
    "infer_math_dimension",
    "infer_unit",
    "integrate_pv_work",
    "interpolate_at_x",
    "interpolate_pv_state",
    "map_time_to_theta",
    "math_channels_for_run",
    "merge_math_channel",
    "resolve_cycle_frequency",
    "resolve_gas_cp",
    "sanitize_identifier",
    "si_to_display",
    "steady_iteration_bounds",
]
