"""The targets stage applies manual picks and their consensus poses without new docking.

Synthetic spectrum ids and poses only; nothing here reads data/ or outputs/.
"""
from __future__ import annotations

import csv

import pytest

from biohack import __main__ as pipeline

TARGET_IDS = pipeline.TARGET_IDS
IDS = [f"S{n:03d}" for n in range(1, 21)]
PICKS = {t: IDS[(t - 1) * 3:(t - 1) * 3 + 3] for t in TARGET_IDS}       # 3 distinct per target
EXPECTED_CSV = "target_id,spectrum_id,rank\n" + "".join(
    f"{t},{sid},{rank}\n" for t in TARGET_IDS for rank, sid in enumerate(PICKS[t], 1))


def sdf(titles: list[str]) -> str:
    return "".join(f"{title}\n  synthetic\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n"
                   f">  <spectrum_id>\n{title}\n\n$$$$\n" for title in titles)


@pytest.fixture
def layout(tmp_path, monkeypatch):
    spectra = tmp_path / "spectra.mgf"
    spectra.write_text("".join(f"BEGIN IONS\nTITLE={sid}\n100.0 1.0\nEND IONS\n" for sid in IDS))
    paths = {
        "SPECTRA": spectra,
        "MANUAL_PICKS": tmp_path / "manual_picks.csv",
        "CONSENSUS_POSES": tmp_path / "assets" / "consensus_poses",
        "FALLBACK_POSES": tmp_path / "outputs" / "consensus_poses",
        "TARGETS": tmp_path / "submission" / "targets.csv",
        "POSES": tmp_path / "submission" / "poses",
        "STAGED": tmp_path / "docking_results",
    }
    for name in ("SPECTRA", "MANUAL_PICKS", "TARGETS", "POSES", "STAGED"):
        monkeypatch.setattr(pipeline, name, paths[name])
    monkeypatch.setattr(pipeline, "CONSENSUS_POSES",
                        (paths["CONSENSUS_POSES"], paths["FALLBACK_POSES"]))
    return paths


def write_manual(path, picks=PICKS):
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["target_id", "spectrum_id", "rank", "reason"])
        for target, sids in picks.items():
            for rank, sid in enumerate(sids, 1):
                writer.writerow([target, sid, rank, "synthetic"])


def write_poses(folder, picks=PICKS):
    folder.mkdir(parents=True, exist_ok=True)
    for target, sids in picks.items():
        (folder / f"target_{target}.sdf").write_text(sdf(sids))


def test_manual_picks_and_consensus_poses_installed_without_docking(layout):
    write_manual(layout["MANUAL_PICKS"])
    write_poses(layout["CONSENSUS_POSES"])
    pipeline.stage_targets(docked=False)
    assert layout["TARGETS"].read_bytes() == EXPECTED_CSV.encode()
    for target in TARGET_IDS:
        name = f"target_{target}.sdf"
        assert (layout["POSES"] / name).read_bytes() == (layout["CONSENSUS_POSES"] / name).read_bytes()


def test_mismatched_consensus_poses_leave_existing_poses(layout):
    write_manual(layout["MANUAL_PICKS"])
    wrong = dict(PICKS)
    wrong[4] = [PICKS[4][0], PICKS[4][1], "S020"]
    write_poses(layout["CONSENSUS_POSES"], wrong)
    layout["POSES"].mkdir(parents=True)
    existing = layout["POSES"] / "target_1.sdf"
    existing.write_text("old\n")
    pipeline.stage_targets(docked=False)
    assert layout["TARGETS"].read_bytes() == EXPECTED_CSV.encode()
    assert existing.read_text() == "old\n"
    assert sorted(p.name for p in layout["POSES"].iterdir()) == ["target_1.sdf"]


def test_missing_consensus_folder_still_applies_picks(layout):
    write_manual(layout["MANUAL_PICKS"])
    pipeline.stage_targets(docked=False)
    assert layout["TARGETS"].read_bytes() == EXPECTED_CSV.encode()
    assert not layout["POSES"].exists()


def test_nothing_changes_without_manual_picks_or_docking(layout):
    write_poses(layout["CONSENSUS_POSES"])
    layout["TARGETS"].parent.mkdir(parents=True)
    layout["TARGETS"].write_text("untouched\n")
    pipeline.stage_targets(docked=False)
    assert layout["TARGETS"].read_text() == "untouched\n"
    assert not layout["POSES"].exists()


def test_docking_fills_ranks_manual_picks_leave_open(layout):
    write_manual(layout["MANUAL_PICKS"], {1: [PICKS[1][0]]})
    docking = {t: PICKS[t] for t in TARGET_IDS}
    docking[1] = ["S020", PICKS[1][0], "S019"]
    staged = layout["STAGED"]
    write_poses(staged / "poses", docking)
    staged.mkdir(exist_ok=True)
    with (staged / "targets.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["target_id", "spectrum_id", "rank"])
        for target, sids in docking.items():
            for rank, sid in enumerate(sids, 1):
                writer.writerow([target, sid, rank])
    pipeline.stage_targets(docked=True)
    rows = list(csv.DictReader(layout["TARGETS"].open()))
    assert [r["spectrum_id"] for r in rows if r["target_id"] == "1"] == [PICKS[1][0], "S020", "S019"]
    # no consensus folder, so this run's docking poses are installed
    assert (layout["POSES"] / "target_2.sdf").read_text() == sdf(PICKS[2])


def test_outputs_folder_is_a_fallback_for_the_tracked_poses(layout):
    write_manual(layout["MANUAL_PICKS"])
    write_poses(layout["FALLBACK_POSES"])
    pipeline.stage_targets(docked=False)
    assert (layout["POSES"] / "target_3.sdf").read_text() == sdf(PICKS[3])


def test_tracked_poses_win_over_the_fallback(layout):
    write_manual(layout["MANUAL_PICKS"])
    write_poses(layout["CONSENSUS_POSES"])
    write_poses(layout["FALLBACK_POSES"])
    (layout["FALLBACK_POSES"] / "target_3.sdf").write_text(sdf(PICKS[3]) + "\n")   # differs in bytes
    pipeline.stage_targets(docked=False)
    for target in TARGET_IDS:
        name = f"target_{target}.sdf"
        assert (layout["POSES"] / name).read_bytes() == (layout["CONSENSUS_POSES"] / name).read_bytes()


def test_mismatched_tracked_poses_fall_back_to_matching_outputs(layout):
    write_manual(layout["MANUAL_PICKS"])
    wrong = dict(PICKS)
    wrong[2] = ["S020", *PICKS[2][1:]]
    write_poses(layout["CONSENSUS_POSES"], wrong)
    write_poses(layout["FALLBACK_POSES"])
    pipeline.stage_targets(docked=False)
    assert (layout["POSES"] / "target_2.sdf").read_bytes() == \
        (layout["FALLBACK_POSES"] / "target_2.sdf").read_bytes()
