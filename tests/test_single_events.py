import csv
import importlib.util
import sys
from pathlib import Path
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "tools" / "analysis" / "single_events.py"
BKJD_TO_MJD = 2454833.0 - 2400000.5
SPEC = importlib.util.spec_from_file_location("single_events_under_test", SCRIPT)
SINGLE_EVENTS = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SINGLE_EVENTS)


def ses_line(kic, duration, rank, ses, time, edge=0):
    suffix = f" {int(bool(edge))}" if edge is not None else ""
    return f"ses {kic} {duration:g} {rank} {ses:g} {time:g}{suffix}"


def run_selection(tmp_path, events, durations=None, tce_rows=None, **options):
    event_dir = tmp_path / "stars"
    event_dir.mkdir(parents=True)

    floor_durations = durations or sorted({event[1] for event in events})
    lines = [ses_line(*event) for event in events]
    for duration in floor_durations:
        lines.extend(
            ses_line(1234567, duration, rank, 1.0, 57000.0 + rank)
            for rank in range(10, 15)
        )
    (event_dir / "star.txt").write_text("\n".join(lines) + "\n")

    output = tmp_path / "selected"
    arguments = [
        str(SCRIPT),
        str(event_dir),
        "--out",
        str(output),
    ]
    if tce_rows is not None:
        known = tmp_path / "known_tce.csv"
        with known.open("w", newline="") as f:
            writer = csv.DictWriter(
                f,
                fieldnames=[
                    "kepid",
                    "tce_period",
                    "tce_time0bk",
                    "tce_duration",
                    "tce_max_mult_ev",
                ],
            )
            writer.writeheader()
            writer.writerows(tce_rows)
        arguments.extend(["--tce", str(known)])

    for name, value in options.items():
        arguments.extend([f"--{name.replace('_', '-')}", str(value)])

    with patch.object(sys, "argv", arguments):
        assert SINGLE_EVENTS.main() == 0

    def read(name):
        path = Path(f"{output}_{name}.csv")
        if not path.exists():
            return []
        with path.open(newline="") as f:
            return list(csv.DictReader(f))

    return read("single"), read("double")


def test_clean_single_transit_is_kept(tmp_path):
    singles, doubles = run_selection(
        tmp_path,
        [(1234567, 6.0, 1, 10.0, 55000.0)],
    )

    assert len(singles) == 1
    assert float(singles[0]["time_mjd"]) == 55000.0
    assert not doubles


def test_second_transit_at_half_strength_is_not_a_double(tmp_path):
    events = [
        (1234567, 6.0, 1, 10.0, 55000.0),
        (1234567, 6.0, 2, 5.0, 55200.0),
    ]

    # With realistic thresholds, the half-strength event never becomes "strong";
    # the star is retained as a single instead.
    singles, doubles = run_selection(tmp_path / "realistic", events, min_ses=4)
    assert [float(row["time_mjd"]) for row in singles] == [55000.0]
    assert not doubles

    # If it is admitted to the strong set, the default strength ratio 2/1.5 rejects it.
    singles, doubles = run_selection(
        tmp_path / "matching",
        events,
        min_ses=4,
        strong=4,
    )
    assert not singles
    assert not doubles


def test_event_at_known_transit_is_dropped_and_nearby_real_single_is_lost(tmp_path):
    known_time = 55000.0
    near_known_planet = known_time + 0.6
    independent_event = 55123.4
    known_rows = [
        {
            "kepid": 1234567,
            "tce_period": 1000.0,
            "tce_time0bk": known_time - BKJD_TO_MJD,
            "tce_duration": 6.0,
            "tce_max_mult_ev": 10.0,
        }
    ]

    singles, doubles = run_selection(
        tmp_path,
        [
            (1234567, 6.0, 1, 10.0, near_known_planet),
            (1234567, 6.0, 2, 9.0, independent_event),
        ],
        tce_rows=known_rows,
    )

    assert len(singles) == 1
    assert float(singles[0]["time_mjd"]) == independent_event
    assert not doubles


def test_competitor_exactly_at_second_threshold_disqualifies_single(tmp_path):
    events = [
        (1234567, 6.0, 1, 10.0, 55000.0),
        (1234567, 6.0, 2, 7.5, 55200.0),
    ]

    singles, doubles = run_selection(tmp_path, events)

    assert not singles
    assert not doubles


def test_competitor_just_below_second_threshold_keeps_single(tmp_path):
    events = [
        (1234567, 6.0, 1, 10.0, 55000.0),
        (1234567, 6.0, 2, 7.499, 55200.0),
    ]

    singles, doubles = run_selection(tmp_path, events)

    assert len(singles) == 1
    assert float(singles[0]["time_mjd"]) == 55000.0
    assert not doubles


def test_duration_ratio_exactly_two_is_accepted(tmp_path):
    singles, doubles = run_selection(
        tmp_path,
        [
            (1234567, 6.0, 1, 10.0, 55000.0),
            (1234567, 12.0, 1, 10.0, 55200.0),
        ],
        durations=[6.0, 12.0],
    )

    assert not singles
    assert len(doubles) == 1
    assert float(doubles[0]["dur1_h"]) == 6.0
    assert float(doubles[0]["dur2_h"]) == 12.0


def test_duration_ratio_just_above_two_is_rejected(tmp_path):
    singles, doubles = run_selection(
        tmp_path,
        [
            (1234567, 6.0, 1, 10.0, 55000.0),
            (1234567, 12.01, 1, 10.0, 55200.0),
        ],
        durations=[6.0, 12.01],
    )

    assert not singles
    assert not doubles
