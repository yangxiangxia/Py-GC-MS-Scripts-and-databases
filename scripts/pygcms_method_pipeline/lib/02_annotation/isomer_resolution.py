"""Partition reviewed areas using the original eRah components and CDF ion traces.

No realignment, reintegration or structure assignment takes place here.
"""

from collections import defaultdict, Counter
import csv
import re
from itertools import combinations
import numpy as np
from scipy.io import netcdf_file


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def index(path, key):
    rows = read(path)
    out = {t[key]: t for t in rows}
    if len(out) != len(rows):
        raise ValueError(f"Duplicate {key} in {path}")
    return out


def write(path, rows, fields=None):
    with path.open("w", encoding="utf-8-sig", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=fields or list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def restore(a, out):
    base = index(out / "final_compound_area_matrix.csv", "CompoundID")
    samples = [s for s in next(iter(base.values())) if s != "CompoundID"]
    bm = index(a / "02_block_feature_to_global_feature_map.csv", "block_feature_id")
    gm = index(out / "final_compound_membership.csv", "GlobalFeatureID")
    mat = index(a / "02_global_feature_area_matrix.csv", "GlobalFeatureID")
    replace = {}
    audit = a / "01_post_alignment_feature_consolidation_group_audit.csv"
    if audit.is_file():
        for r in read(audit):
            for b in r["original_block_feature_ids"].split(";"):
                if b in replace:
                    raise ValueError(f"Duplicate consolidation of {b}")
                replace[b] = r["final_feature_id"]
    hits = defaultdict(lambda: defaultdict(list))
    totals = Counter()
    seen = set()
    # The default working pipeline stores original eRah peaks. The packaged
    # alignment records membership after singleton repair in within_rt_peaks.
    for block in sorted(a.glob("block*")):
        if not block.is_dir():
            continue
        repaired = block / "within_rt_peaks.csv"
        path = repaired if repaired.is_file() else block / "source_peaks.csv"
        if not path.exists():
            continue
        for r in read(path):
            s = r["sample"]
            key = (s, r["peak_id"])
            if key in seen or s not in samples:
                raise ValueError(f"Unexpected or duplicate source peak {key}")
            seen.add(key)
            if path == repaired:
                r.update(block=block.name, RT=r["original_min"])
                b = r["block_feature_id"]
            else:
                if int(r["AlignID"]) == 0:
                    continue
                raw = r["block"] + "__" + r["AlignID"]
                b = replace.get(raw, raw)
            g = bm[b]["GlobalFeatureID"]
            amount = float(r["area"])
            if not np.isfinite(amount) or amount < 0:
                raise ValueError(f"Invalid area for {key}")
            totals[g, s] += amount
            if g in gm:
                r.update(GF=g)
                hits[gm[g]["CompoundID"]][s].append(r)
    if set(hits) != set(base) or not set(gm).issubset(mat):
        raise ValueError(
            "Incomplete source mapping. Run Stage 01 in a fresh directory before finalization."
        )
    for g, t in mat.items():
        for s in samples:
            if totals[g, s] != float(t[s]):
                raise ValueError(f"Unbalanced source area for {g}, {s}")
    return samples, base, hits, gm


def competition(main, top_n):
    return competition_from_hits(read(main / "annotation_candidate_evidence.csv"), top_n)


def competition_from_hits(rows, top_n=5):
    """Use the same evidence before review and during post-review EIC checks."""
    cand = defaultdict(dict)
    for r in rows:
        # Missing or nonfinite library evidence cannot support a split.
        try:
            rank = int(r["rank"])
            delta = abs(float(r["abs_delta_RI"]))
            score = float(r["score_0_1000"])
        except (TypeError, ValueError):
            continue
        if r.get("identity_formula_status") in {"conflict", "isotope_conflict"}:
            continue
        blocks = {r[field].strip().upper().split("-")[0]
                  for field in ("InChIKey", "resolved_InChIKey") if r.get(field)}
        if len(blocks) != 1:
            continue
        key = next(iter(blocks))
        if (
            r["RI_status"] != "supported"
            or not 1 <= rank <= min(5, top_n)
            or not delta <= 20
            or not 950 <= score <= 1000
            or not r["Formula"]
            or not re.fullmatch("[A-Z]{14}", key)
        ):
            continue
        q = cand[r["GlobalFeatureID"], r["Formula"]]
        if key not in q or float(q[key]["score_0_1000"]) < score:
            q[key] = r
    groups = defaultdict(list)
    for (g, f), q in cand.items():
        if len(q) >= 2:
            groups[g].extend(q.values())
    return groups


def get_eic(path, masses):
    with netcdf_file(path, "r", mmap=False) as nc:
        v = nc.variables
        clock = v["scan_acquisition_time"]
        unit = getattr(clock, "units", b"s")
        if isinstance(unit, bytes):
            unit = unit.decode("ascii")
        if unit.strip().lower() not in {"s", "sec", "second", "seconds"}:
            raise ValueError(f"Unsupported time units in {path}: {unit}")
        t = clock[:].astype(float)
        counts = v["point_count"][:].copy()
        if not np.array_equal(v["scan_index"][:], np.r_[0, counts.cumsum()[:-1]]):
            raise ValueError(f"Invalid scan index in {path}")
        mz = np.rint(v["mass_values"][:]).astype(int)
        y = v["intensity_values"][:].copy()
        raw = {
            m: (
                np.add.reduceat(
                    np.where(mz == m, y, 0.0).astype(float),
                    np.r_[0, counts.cumsum()[:-1]],
                )
                if counts.min() > 0
                else np.bincount(
                    np.repeat(np.arange(len(t)), counts),
                    np.where(mz == m, y, 0.0),
                    minlength=len(t),
                )
            )
            for m in masses
        }
    return t, raw


def check_apex(trace, k):
    if k < 4 or k + 4 >= len(trace[0]):
        return False
    a = [k - 4 + int(x[k - 4 : k + 5].argmax()) for x in trace]
    return (
        all(abs(j - k) <= 2 and x[j] > 0 for j, x in zip(a, trace))
        and max(a) - min(a) <= 2
    )


def separated(trace, h, k):
    if k - h <= 1 or not (check_apex(trace, h) and check_apex(trace, k)):
        return False
    low = [np.minimum(x[h - 4 : h + 5].max(), x[k - 4 : k + 5].max()) for x in trace]
    return bool(
        np.logical_and.reduce(
            [x[h + 1 : k] <= 0.80 * y for x, y in zip(trace, low)]
        ).any()
    )


def probe(out, cdf, ss, hits, meta, groups):
    files = {f.stem: f for f in cdf.iterdir() if f.suffix.lower() == ".cdf"}
    ions = {}
    evidence = []
    fields = [
        "parent",
        "GlobalFeatureID",
        "Name",
        "InChIKey",
        "Formula",
        "score_0_1000",
        "abs_delta_RI",
        "library",
    ]
    for c, t in meta.items():
        for g in t["source_feature_ids"].split(";"):
            if g not in groups:
                continue
            mz = [
                int(x.split(":")[0])
                for x in t["representative_characteristic_ions"].split()[:2]
            ]
            if len(set(mz)) == 2:
                ions[c] = mz
            for r in groups[g]:
                evidence.append(dict(parent=c, **{k: r[k] for k in fields[1:]}))
    write(out / "isomer_competition.csv", evidence, fields)
    scans = defaultdict(dict)
    pairs = []
    assess = defaultdict(dict)
    for s in ss:
        masses = set(m for c, v in ions.items() if s in hits[c] for m in v)
        t, y = get_eic(files[s], masses)
        if len(t) < 11 or not np.all(np.isfinite(t)) or np.any(np.diff(t) <= 0):
            raise ValueError(f"Invalid scan clock for {s}")
        for c, z in hits.items():
            if s not in z:
                continue
            for r in z[s]:
                # eRah uses a 1-based scan and the interval between scans 10 and 11.
                period = t[10] - t[9]
                pos = (60 * float(r["RT"]) - t[0]) / period
                ix = int(round(pos))
                if abs(pos - ix) * period > min(
                    0.0031, 0.49 * period
                ) or not 1 <= ix <= len(t):
                    raise ValueError(f"Cannot map eRah time to scan in {s}")
                if r.get("scan") not in (None, "", "NA") and int(r["scan"]) != ix:
                    raise ValueError(f"Original scan does not match the saved clock in {s}")
                r.update(scan=ix, raw_sec=t[ix - 1])
            slots = sorted({r["scan"] for r in z[s]})
            scans[c][s] = slots
            if c not in ions:
                continue
            trace = [y[m] for m in ions[c]]
            passed = []
            for h, k in zip(slots, slots[1:]):
                ok = separated(trace, h - 1, k - 1)
                passed.append(ok)
                pairs.append(
                    dict(
                        parent=c,
                        sample=s,
                        ions="/".join(map(str, ions[c])),
                        scan1=h,
                        scan2=k,
                        gap=t[k - 1] - t[h - 1],
                        apex1=check_apex(trace, h - 1),
                        apex2=check_apex(trace, k - 1),
                        passed=ok,
                    )
                )
            assess[c][s] = bool(passed) and all(passed)

    write(
        out / "isomer_eic_pairs.csv",
        pairs,
        [
            "parent",
            "sample",
            "ions",
            "scan1",
            "scan2",
            "gap",
            "apex1",
            "apex2",
            "passed",
        ],
    )
    return ions, scans, assess


def decide(c, scans, assess, threshold):
    # A repeated complete pattern is necessary. A single signal with multiple
    # candidates never generates rows; same-scan contributions stay together.
    u = scans[c]
    n = max(map(len, u.values()))
    if n < 2:
        return "one_position_per_sample", {}, 0
    refs = [s for s in u if len(u[s]) == n and assess[c][s]]
    if len(refs) < threshold:
        return "insufficient_repeated_separation", {}, len(refs)
    gaps = np.diff(np.array([u[s] for s in refs]), axis=1)
    # Two apex tolerances (+/-2 scans each) per gap, shared across samples.
    if (np.ptp(gaps, axis=0) > 8).any():
        return "inconsistent_peak_spacing", {}, len(refs)
    choice = {}
    for sample, t in u.items():
        if len(t) == n:
            choice[sample] = tuple(range(n))
            continue
        # Only decide the slot of an existing member of this parent. Other
        # aligned features keep their RT, alignment and membership intact.
        guesses = []
        for s in refs:
            near = sorted(
                (abs(z[s][0] - np.median(u[s])), z[sample][0] - z[s][0])
                for key, z in scans.items()
                if key != c and len(z.get(sample, [])) == len(z.get(s, [])) == 1
            )
            if near:
                offset = np.median([x[1] for x in near[:5]])
                guesses.append(np.array(u[s]) + offset)
        if not guesses:
            return "unresolved_missing_position", {}, len(refs)
        template = np.median(guesses, axis=0)
        ranked = sorted(
            (sum(abs(t[j] - template[k]) for j, k in enumerate(p)), p)
            for p in combinations(range(n), len(t))
        )
        if ranked[1][0] - ranked[0][0] <= 4:
            return "unresolved_missing_position", {}, len(refs)
        choice[sample] = ranked[0][1]
    return "separate", choice, len(refs)


def resolve_isomers(alignment, annotation, out, cdf, threshold, top_n):
    threshold = max(2, threshold)
    ss, base, hits, gm = restore(alignment, out)
    meta = index(out / "final_compounds.csv", "CompoundID")
    groups = competition(annotation, top_n)
    ions, scans, assess = probe(out, cdf, ss, hits, meta, groups)
    decisions = []
    ledger = []
    final = []
    positions = []
    matrix = []
    members = []
    for c, t in base.items():
        parent = meta[c]
        name = parent["final_identification"]
        z = hits[c]
        action, choice, nref = (
            decide(c, scans, assess, threshold)
            if c in ions
            else ("no_strong_competition", {}, 0)
        )
        if c not in ions and any(
            g in groups for g in parent["source_feature_ids"].split(";")
        ):
            action = "insufficient_ions"
        n = max(map(len, choice.values())) if choice else 1
        ids = [f"{c}.{j+1}" for j in range(n)] if n > 1 else [c]
        decisions.append(
            dict(
                parent=c,
                name=name,
                competition=c in ions,
                ions="/".join(map(str, ions.get(c, []))),
                max_scans=max(map(len, scans[c].values())),
                support=nref,
                action=action,
                result=";".join(ids),
            )
        )
        area = [dict.fromkeys(ss, 0.0) for _ in ids]
        times = [[] for _ in ids]
        by_gf = [defaultdict(Counter) for _ in ids]
        for s, rows in z.items():
            ranks = dict(zip(scans[c][s], choice[s])) if choice else {}
            for r in rows:
                j = ranks[r["scan"]] if choice else 0
                amount = float(r["area"])
                area[j][s] += amount
                by_gf[j][r["GF"]][s] += amount
                times[j].append(r["raw_sec"] / 60)
                ledger.append(
                    dict(
                        parent=c,
                        new_ID=ids[j],
                        sample=s,
                        peak_id=r["peak_id"],
                        block=r["block"],
                        AlignID=r["AlignID"],
                        GF=r["GF"],
                        scan=r["scan"],
                        raw_min=r["raw_sec"] / 60,
                        area=r["area"],
                    )
                )
        for s in ss:
            if sum(m[s] for m in area) != float(t[s]):
                raise ValueError(f"Area mismatch for {c}, {s}")
        for j, k in enumerate(ids):
            a = area[j]
            found = sum(x > 0 for x in a.values())
            row = dict(parent, CompoundID=k)
            features = [
                g for g in parent["source_feature_ids"].split(";") if g in by_gf[j]
            ]
            if n > 1:
                if found < threshold:
                    raise ValueError(f"Insufficient support for {k}")
                for field in [
                    "final_InChIKey",
                    "original_RT_min",
                    "corrected_RT_min",
                    "measured_RI",
                    "reference_RI",
                    "Delta_RI",
                ]:
                    row[field] = ""
                for field in ("final_SMILES", "final_SMILES_source", "final_SMILES_match_type"):
                    if field in row:
                        row[field] = ""
                row.update(
                    source_feature_ids=";".join(features),
                    n_source_features=len(features),
                    final_identification=f"{name} [RT peak {j+1}]",
                    Identification_Status="RT-resolved signal, structure unresolved",
                    FoundIn=found,
                    total_area=sum(a.values()),
                )
                positions.append(
                    dict(
                        parent=c,
                        new_ID=k,
                        candidate_group=name,
                        peak_order=j + 1,
                        raw_RT_median_min=np.median(times[j]),
                        raw_RT_min=min(times[j]),
                        raw_RT_max=max(times[j]),
                        FoundIn=found,
                        area=sum(a.values()),
                        full_EIC_support=nref,
                    )
                )
            final.append(row)
            matrix.append(dict(CompoundID=k, **a))
            for g in features:
                # The identification fields here describe the reviewed source GF.
                values = by_gf[j][g].values()
                members.append(
                    dict(
                        gm[g],
                        CompoundID=k,
                        FoundIn=sum(x > 0 for x in values),
                        feature_total_area=sum(values),
                    )
                )
    if len({r["CompoundID"] for r in final}) != len(final):
        raise ValueError("Duplicate output ID")
    summary = read(out / "post_review_merge_summary.csv")
    summary[0].update(
        post_review_policy="legacy_with_isomer_resolution",
        before_isomer_resolution=len(base),
        final_compounds=len(final),
        split_groups=sum(d["action"] == "separate" for d in decisions),
    )
    write(out / "post_review_merge_summary.csv", summary)
    write(out / "final_compounds.csv", final)
    write(out / "final_compound_area_matrix.csv", matrix)
    write(out / "final_compound_membership.csv", members)
    write(out / "isomer_source_members.csv", ledger)
    write(
        out / "isomer_positions.csv",
        positions,
        [
            "parent",
            "new_ID",
            "candidate_group",
            "peak_order",
            "raw_RT_median_min",
            "raw_RT_min",
            "raw_RT_max",
            "FoundIn",
            "area",
            "full_EIC_support",
        ],
    )
    write(out / "isomer_decisions.csv", decisions)
    print(
        f"Isomer review: {len(base)} groups -> {len(final)} signals. Areas verified in {len(ss)} samples."
    )
