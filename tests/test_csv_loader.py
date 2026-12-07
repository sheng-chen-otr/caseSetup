"""Tests for CSV/TSV telemetry loader, multi-line header/unit parsing, and workspace config."""

from __future__ import annotations

import numpy as np
import pytest

from src.core.workspace import CaseConfig
from src.io.csv_loader import (
    CsvColumnConfig,
    CsvDataLoader,
    CsvImportConfig,
    inspect_csv_preview,
)


def test_time_based_csv_with_inline_units(tmp_path):
    csv_file = tmp_path / "sim_1d.csv"
    csv_file.write_text(
        "# 1D reference simulation\n"
        "Time [ms], Pressure [bar], Temperature (K)\n"
        "0.0, 1.0, 300.0\n"
        "10.0, 2.5, 350.0\n"
        "20.0, 5.0, 400.0\n",
        encoding="utf-8",
    )

    loader = CsvDataLoader()
    assert loader.can_load(csv_file)

    run = loader.load(csv_file)
    assert run.name == "sim_1d"
    assert run.source_type == "experimental"

    p_ch = run.get_channel("gas.pressure")
    t_ch = run.get_channel("gas.temperature")
    assert p_ch is not None
    assert t_ch is not None
    assert p_ch.unit_verified is True
    assert p_ch.source_unit == "bar"
    assert np.allclose(p_ch.time_s, [0.0, 0.01, 0.02])
    assert np.allclose(p_ch.values_si, [1e5, 2.5e5, 5e5])
    assert np.allclose(t_ch.values_si, [300.0, 350.0, 400.0])


def test_crank_angle_multiline_header_and_units_row(tmp_path):
    csv_file = tmp_path / "bench_ca.csv"
    csv_file.write_text(
        "Test Bench Export v2\n"
        "CrankAngle, p_cyl, T_cyl\n"
        "[deg], [MPa], [°C]\n"
        "0.0, 0.1, 26.85\n"
        "90.0, 0.5, 126.85\n"
        "180.0, 1.0, 226.85\n",
        encoding="utf-8",
    )

    preview = inspect_csv_preview(csv_file)
    assert preview.suggested_header_row == 1
    assert preview.suggested_units_row == 2
    assert preview.suggested_data_start_row == 3
    assert preview.suggested_x_kind == "theta_deg"
    assert preview.suggested_x_unit == "deg"

    run = CsvDataLoader().load(csv_file)
    p_ch = run.get_channel("gas.pressure")
    t_ch = run.get_channel("gas.temperature")
    assert p_ch is not None and t_ch is not None
    assert p_ch.theta_deg is not None
    assert np.allclose(p_ch.theta_deg, [0.0, 90.0, 180.0])
    assert np.allclose(p_ch.values_si, [1e5, 5e5, 1e6])
    assert np.allclose(t_ch.values_si, [300.0, 400.0, 500.0])


def test_user_import_config_overrides_and_roundtrip(tmp_path):
    csv_file = tmp_path / "custom.tsv"
    csv_file.write_text(
        "angle\tcolA\tcolB\n"
        "0.0\t100.0\t999.0\n"
        "3.141592653589793\t200.0\t888.0\n",
        encoding="utf-8",
    )

    cfg = CsvImportConfig(
        delimiter="\t",
        header_row=0,
        x_column="angle",
        x_kind="theta_deg",
        x_unit="rad",
        run_name="Ref Method",
        source_type="cfd",
        run_mode="cyclic",
        line_style="dotted",
        marker="s",
        columns=[
            CsvColumnConfig(
                source_column="colA",
                channel_name="CylPressure",
                canonical_key="gas.pressure",
                source_unit="kPa",
                enabled=True,
            ),
            CsvColumnConfig(
                source_column="colB",
                channel_name="Ignored",
                enabled=False,
            ),
        ],
    )
    restored = CsvImportConfig.from_dict(cfg.to_dict())
    assert restored.line_style == "dotted"
    assert restored.marker == "s"

    run = CsvDataLoader().load(csv_file, config=restored)
    assert run.name == "Ref Method"
    assert run.source_type == "cfd"
    assert run.run_mode == "cyclic"
    assert "CylPressure" in run.channels
    assert "Ignored" not in run.channels

    ch = run.get_channel("gas.pressure")
    assert ch is not None
    assert np.allclose(ch.theta_deg, [0.0, 180.0])
    assert np.allclose(ch.values_si, [1e5, 2e5])


def test_case_config_persists_style_and_csv_config():
    cfg = CaseConfig(
        run_id="csv_test_1",
        name="Ref CSV",
        source_path="/tmp/ref.csv",
        color="#FFAA00",
        line_style="dashed",
        marker="t",
        csv_import_config={"x_kind": "time", "x_unit": "ms"},
    )
    restored = CaseConfig.from_dict(cfg.to_dict())
    assert restored.line_style == "dashed"
    assert restored.marker == "t"
    assert restored.csv_import_config == {"x_kind": "time", "x_unit": "ms"}
