"""Tests for CSV/TSV telemetry loader, multi-line header/unit parsing, and workspace config."""

from __future__ import annotations

import numpy as np
import pytest

from src.core.models import RunTransform
from src.core.workspace import CaseConfig, extract_xy_segments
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
        transform={"y_scale": -1.0, "invert_x": True},
    )
    restored = CaseConfig.from_dict(cfg.to_dict())
    assert restored.line_style == "dashed"
    assert restored.marker == "t"
    assert restored.csv_import_config == {"x_kind": "time", "x_unit": "ms"}
    assert restored.transform == {"y_scale": -1.0, "invert_x": True}


def test_csv_import_invert_x_and_column_y(tmp_path):
    csv_file = tmp_path / "dir_test.csv"
    csv_file.write_text(
        "Time [s], Torque [N m], Pressure [bar]\n"
        "0.0, 10.0, 1.0\n"
        "0.2, 30.0, 2.0\n"
        "1.0, 50.0, 5.0\n",
        encoding="utf-8",
    )

    cfg = CsvImportConfig(
        header_row=0,
        x_column="Time [s]",
        x_kind="time",
        x_unit="s",
        invert_x=True,
        columns=[
            CsvColumnConfig(
                source_column="Torque [N m]",
                channel_name="Torque",
                source_unit="N*m",
                invert=True,
            ),
            CsvColumnConfig(
                source_column="Pressure [bar]",
                channel_name="Pressure",
                source_unit="bar",
                invert=False,
            ),
        ],
    )
    run = CsvDataLoader().load(csv_file, config=cfg)
    t_ch = run.get_channel("Torque")
    p_ch = run.get_channel("Pressure")
    assert t_ch is not None and p_ch is not None
    # X mirrored across [0.0, 1.0] and sorted ascending: [0.0, 0.8, 1.0]
    assert np.allclose(t_ch.time_s, [0.0, 0.8, 1.0])
    # Torque inverted in both X order and Y sign
    assert np.allclose(t_ch.values_si, [-50.0, -30.0, -10.0])
    # Pressure reversed in X only, Y stays positive
    assert np.allclose(p_ch.values_si, [5e5, 2e5, 1e5])


def test_live_run_transform_invert_x_and_y(tmp_path):
    csv_file = tmp_path / "live_flip.csv"
    csv_file.write_text(
        "CrankAngle [deg], Torque [N*m]\n"
        "0.0, 10.0\n"
        "90.0, 40.0\n"
        "180.0, 20.0\n"
        "270.0, -5.0\n",
        encoding="utf-8",
    )
    run = CsvDataLoader().load(csv_file)
    ch = run.get_channel("Torque")
    assert ch is not None

    tf = RunTransform(y_scale=-1.0, invert_x=True)
    tf_rt = RunTransform.from_dict(tf.to_dict())
    assert tf_rt.invert_x is True
    assert tf_rt.y_scale == -1.0

    segs = extract_xy_segments(ch, x_mode="crank_angle", transform=tf_rt)
    assert len(segs) == 1
    _lbl, xs, ys = segs[0]
    # [0, 90, 180, 270] mirrored within [0, 270] -> [0, 90, 180, 270] with reversed & negated Y
    assert np.allclose(xs, [0.0, 90.0, 180.0, 270.0])
    assert np.allclose(ys, [5.0, -20.0, -40.0, -10.0])
