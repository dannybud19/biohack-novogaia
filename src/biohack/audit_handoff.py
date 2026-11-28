"""Trace submitted binder guesses through existing CSVs without modifying them."""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path


TRACE_COLUMNS = ("target_id", "spectrum_id", "rank", "ligand_id", "smiles",
                 "docking_row", "pose_file", "docking_score", "status", "reason")


def _read(path: Path | None, label: str, required: set[str], issues: list[str]):
    if path is None or not path.is_file():
        return None, f"missing {label}" + (f" ({path})" if path else "")
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream, strict=True)
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)):
            return None, f"{label}: repeated CSV columns"
        missing = required - set(fields)
        if missing:
            return None, f"{label}: missing columns {', '.join(sorted(missing))}"
        rows = {}
        seen = {}
        for row in reader:
            number = reader.line_num
            if None in row or None in row.values():
                issues.append(f"{label}:{number}: malformed row")
                continue
            key = tuple(row.values())
            if key in seen:
                issues.append(f"{label}:{number}: duplicate row (first at {seen[key]})")
            seen[key] = number
            rows[number] = row
        return rows, ""


def audit_handoff(predictions, *, ligand_map=None, manifest=None, docking=None, rank_audit=None):
    """Return one trace per nonblank guess and table-wide integrity findings."""
    issues = []
    links, links_error = _read(ligand_map, "ligand map", {"spectrum_id", "ligand_id", "smiles"}, issues)
    queue, queue_error = _read(manifest, "docking manifest", {"ligand_id", "smiles"}, issues)
    results, results_error = _read(docking, "docking results", {"target_id"}, issues)
    selected, selected_error = _read(
        rank_audit, "ranker audit", {"target_id", "spectrum_id", "rank", "docking_row"}, issues,
    )

    by_spectrum = defaultdict(dict)
    mapped_smiles = {}
    conflicts = set()
    for row in (links or {}).values():
        sid, lid, smiles = row["spectrum_id"], row["ligand_id"], row["smiles"]
        if not lid or not smiles:
            issues.append(f"ligand map: missing ligand_id or smiles for {sid!r}")
            continue
        if lid in mapped_smiles and mapped_smiles[lid] != smiles:
            conflicts.add(lid)
            issues.append(f"ligand map: conflicting structures for {lid!r}")
        mapped_smiles[lid] = smiles
        if row.get("evidence_status") != "rejected":
            by_spectrum[sid][lid] = smiles

    manifest_smiles = {}
    for number, row in (queue or {}).items():
        lid, smiles = row["ligand_id"], row["smiles"]
        if not lid or not smiles:
            issues.append(f"docking manifest:{number}: missing ligand_id or smiles")
            continue
        if lid in manifest_smiles:
            conflicts.add(lid)
            issues.append(f"docking manifest:{number}: duplicate ligand_id {lid!r}")
        if lid in mapped_smiles and mapped_smiles[lid] != smiles:
            conflicts.add(lid)
            issues.append(f"docking manifest:{number}: structure conflicts with ligand map for {lid!r}")
        manifest_smiles[lid] = smiles

    result_index = defaultdict(list)
    pose_keys = set()
    for number, row in (results or {}).items():
        target, sid = row["target_id"], row.get("spectrum_id", "")
        lid = row.get("ligand_id", "") or row.get("candidate_id", "")
        if sid:
            result_index[target, "spectrum", sid].append(number)
        elif lid:
            result_index[target, "ligand", lid].append(number)
        else:
            issues.append(f"docking results:{number}: missing spectrum_id and ligand_id")
        pose = row.get("pose_file", "")
        if pose:
            key = (target, sid, lid, pose)
            if key in pose_keys:
                issues.append(f"docking results:{number}: duplicate pose reference for {target!r} {sid or lid!r}")
            pose_keys.add(key)
        if ((links is not None and sid and sid not in by_spectrum)
                or (queue is not None and lid and lid not in manifest_smiles)
                or (links is not None and sid and lid and lid not in by_spectrum.get(sid, {}))):
            issues.append(f"docking results:{number}: orphaned docking row for {target!r} {sid or lid!r}")

    selections = defaultdict(list)
    result_numbers = {str(key) for key in (results or {})}
    for number, row in (selected or {}).items():
        if row["rank"]:
            selections[row["target_id"], row["rank"]].append(row)
            if results is not None and row["docking_row"] not in result_numbers:
                issues.append(f"ranker audit:{number}: unknown docking_row {row['docking_row']!r}")
    for key, rows in selections.items():
        if len(rows) > 1:
            issues.append(f"ranker audit: duplicate selected target and rank {key}")

    traces = []
    for target, picks in sorted(predictions.items()):
        for rank, sid in sorted(picks.items()):
            if not sid:
                continue
            row = dict.fromkeys(TRACE_COLUMNS, "")
            row.update(target_id=target, spectrum_id=sid, rank=rank)
            status, reason = _trace(
                row, by_spectrum.get(sid, {}), manifest_smiles, conflicts,
                results, result_index, selections[target, str(rank)],
                (links_error, queue_error, results_error, selected_error),
            )
            if status == "unverified":
                unavailable = [error for error in (links_error, queue_error, results_error, selected_error)
                               if error and error not in reason]
                reason = "; ".join([reason, *unavailable])
            row.update(status=status, reason=reason)
            traces.append(row)
    return traces, issues


def _trace(trace, proposals, manifest, conflicts, results, index, selections, errors):
    target, sid = trace["target_id"], trace["spectrum_id"]
    links_error, queue_error, results_error, selected_error = errors
    missing = [error for error in errors if error]
    if len(selections) > 1:
        return "conflict", "multiple ranker audit rows for target and rank"
    selection = selections[0] if selections else None
    if selection and selection["spectrum_id"] != sid:
        return "conflict", "ranker audit spectrum_id conflicts with submitted guess"
    if not proposals and not links_error:
        return "unverified", "no eligible spectrum proposal in ligand map"
    if results is None:
        return "unverified", "; ".join(missing)
    if selection:
        raw_number = selection["docking_row"]
        number = int(raw_number) if raw_number.isascii() and raw_number.isdecimal() else None
        if number not in results:
            return "unverified", f"ranker audit references missing docking row {raw_number!r}"
    else:
        matches = set(index.get((target, "spectrum", sid), []))
        for lid in proposals:
            matches.update(index.get((target, "ligand", lid), []))
        if len(matches) != 1:
            return "unverified", ("multiple docking results; missing unique ranker selection"
                                  if matches else "missing docking result or spectrum/ligand join fields")
        number = matches.pop()

    raw = results[number]
    lid = raw.get("ligand_id", "") or raw.get("candidate_id", "")
    smiles = raw.get("smiles", "")
    trace.update(docking_row=number, ligand_id=lid, smiles=smiles, pose_file=raw.get("pose_file", ""),
                 docking_score=raw.get(selection.get("docking_score_column") or "score", "") if selection
                 else raw.get("score", ""))
    if raw["target_id"] != target or (raw.get("spectrum_id") and raw["spectrum_id"] != sid):
        return "conflict", "docking result target_id or spectrum_id conflicts with submitted guess"
    if selection:
        for key, observed in (("docked_ligand_id", lid), ("docked_smiles", smiles),
                              ("pose_file", trace["pose_file"]), ("docking_score", trace["docking_score"])):
            if selection.get(key) and selection[key] != observed:
                return "conflict", f"ranker audit {key} conflicts with docking result"
    if not lid:
        exact = [key for key, value in proposals.items() if smiles and value == smiles]
        if len(exact) == 1:
            lid = exact[0]
        elif smiles and proposals and not exact:
            return "conflict", "docked SMILES does not match any eligible spectrum proposal"
        else:
            reason = "competing structures; missing a distinguishing ligand_id or exact SMILES" if len(proposals) > 1 else "missing explicit docked ligand_id or exact SMILES"
            return "unverified", reason
    trace["ligand_id"] = lid
    if lid in conflicts or (proposals and lid not in proposals):
        return "conflict", "docked ligand_id conflicts with ligand map or manifest"
    if not queue_error and lid not in manifest:
        return "unverified", "docked ligand_id absent from manifest"
    expected = manifest.get(lid) or proposals.get(lid, "")
    if smiles and expected and smiles != expected:
        return "conflict", "docked SMILES conflicts with manifest structure"
    trace["smiles"] = expected or smiles
    if selection:
        if (selection.get("matched_ligand_id") and selection["matched_ligand_id"] != lid
                or selection.get("matched_smiles") and selection["matched_smiles"] != trace["smiles"]):
            return "conflict", "ranker audit matched structure conflicts with docking result or manifest"
    elif not selected_error:
        missing.append("missing selected ranker audit row")
    if not trace["docking_score"]:
        missing.append("missing docking score or score column")
    if missing:
        return "unverified", "; ".join(missing)
    return "verified", "exact ligand and structure trace through manifest, docking result and selected rank"
