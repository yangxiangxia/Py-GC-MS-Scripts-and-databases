"""Validate explicit same-name peak review decisions before aggregating any areas."""
import hashlib
import json
import math

FIELDS = ["GlobalFeatureID_1", "GlobalFeatureID_2", "final_identification", "input_sha256",
          "sample", "area_1", "area_2", "action", "retain_GF", "evidence"]
AUDIT = ["GlobalFeatureID_1", "GlobalFeatureID_2", "action", "sample", "area_1", "area_2",
         "retain_GF", "retained_area", "removed_area", "evidence"]


def apply(pairs, grouped, area_by_id, samples, decisions):
    """Require complete, disjoint pair decisions. Never infer duplication from co-occurrence."""
    expected = {}
    templates = []
    for pair in pairs:
        a, b = ids = (pair["GlobalFeatureID_1"], pair["GlobalFeatureID_2"])
        features = [grouped[g][0] for g in ids]
        key = [(g, f["parsed_final_identification"], f["rt"], f.get("characteristic_ions", ""),
                sorted(area_by_id[g].items())) for g, f in zip(ids, features)]
        digest = hashlib.sha256(json.dumps(key, allow_nan=False).encode()).hexdigest()
        common = [s for s in samples if all(float(area_by_id[g][s] or 0) > 0 for g in ids)]
        for s in common or [""]:
            row = dict(zip(FIELDS, [a, b, pair["final_identification"], digest, s,
                                    area_by_id[a].get(s, ""), area_by_id[b].get(s, ""),
                                    "review", "", ""]))
            expected[a, b, s] = row
            templates.append(row)
    by_pair = {}
    for row in decisions:
        if any(row.get(k) is None for k in FIELDS):
            raise ValueError("Incomplete peak review columns. Use peak_review_template.csv.")
        a, b, s = row["GlobalFeatureID_1"], row["GlobalFeatureID_2"], row["sample"]
        original = expected.get((a, b, s))
        if original is None or any(original[k] != row[k] for k in FIELDS[:7]):
            raise ValueError(f"Unknown or stale peak review: {a}, {b}, {s}")
        selection = by_pair.setdefault((a, b), {})
        if s in selection:
            raise ValueError(f"Duplicate peak decision: {a}, {b}, {s}")
        selection[s] = row

    used = set()
    merges, audit, chosen = [], [], {}
    for pair in pairs:
        a, b = ids = (pair["GlobalFeatureID_1"], pair["GlobalFeatureID_2"])
        selection = by_pair.get(ids)
        if not selection:
            continue
        actions = {r["action"] for r in selection.values()}
        if len(selection) != max(1, pair["n_shared"]) or len(actions) != 1:
            raise ValueError(f"Review all shared samples consistently for {ids}")
        action = actions.pop()
        if action not in ("review", "keep", "deduplicate", "stitch"):
            raise ValueError(f"Invalid peak review action: {action}")
        for s, row in selection.items():
            if action != "review" and not row["evidence"].strip():
                raise ValueError(f"Missing evidence for {ids}")
            if action == "deduplicate":
                if not s or row["retain_GF"] not in ids:
                    raise ValueError(f"Select one source for each shared sample of {ids}")
            elif row["retain_GF"]:
                raise ValueError("Only deduplicate can specify retain_GF")
        if action in ("keep", "review"):
            pair["decision"] = action
            continue
        if action == "stitch" and pair["n_shared"]:
            raise ValueError(f"Cannot stitch co-occurring peaks: {ids}")
        if used.intersection(ids):
            raise ValueError(f"Conflicting merges involving {ids}")
        for field in ("parsed_final_formula", "final_InChIKey"):
            values = {str(grouped[g][0].get(field) or "").strip() for g in ids}
            if len(values - {""}) > 1:
                raise ValueError(f"Conflicting identity evidence for {ids}: {field}")
        if any(not any(float(area_by_id[g][s]) > 0 for s in samples) for g in ids):
            raise ValueError(f"Cannot merge a feature with no detections: {ids}")
        used.update(ids)
        pair["decision"] = action
        grouped[a].extend(grouped.pop(b))
        merges.append({**pair, "merge_rule": action})
        for s in samples:
            x, y = (float(area_by_id[g][s]) for g in ids)
            if not all(math.isfinite(v) and v >= 0 for v in (x,y)):
                raise ValueError(f"Invalid area for {ids}, sample {s}")
            if x == y == 0:
                continue
            row = selection.get(s, selection.get(""))
            source = row["retain_GF"] if x and y else (a if x else b)
            area = x if source == a else y
            chosen[a, s] = area
            audit.append(dict(zip(AUDIT, [a, b, action, s, x, y, source, area,
                                          y if source == a else x,
                                          row["evidence"] if row else "Single source present"])))
    return templates, merges, audit, chosen


def label_key(value):
    """Preserve positional, optical and Greek designations. Group order is immaterial."""
    import unicodedata
    parts = [" ".join(unicodedata.normalize("NFC", part).casefold().split())
             for part in value.split("|")]
    if not all(parts) or not any(ch.isalnum() for ch in value):
        return ""
    return " | ".join(sorted(set(parts)))


def checked_areas(path):
    """Do not silently overwrite sample columns or turn missing observations into zeros."""
    import csv
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        names = reader.fieldnames or []
        normalized = [s.strip() for s in names]
        if ("GlobalFeatureID" not in names or len(names) < 2 or not all(normalized)
                or len(set(normalized)) != len(names) or "CompoundID" in normalized):
            raise ValueError("Expected GlobalFeatureID and unique, nonblank sample names")
        result = []
        for row in reader:
            if None in row:
                raise ValueError(f"Extra area cells at row {reader.line_num}")
            for sample in names:
                if sample == "GlobalFeatureID":
                    continue
                try:
                    value = float(row[sample])
                    if not math.isfinite(value) or value < 0:
                        raise ValueError
                except (ValueError, TypeError) as exc:
                    raise ValueError(f"Invalid area at row {reader.line_num}, sample {sample}") from exc
            result.append(row)
    return result
