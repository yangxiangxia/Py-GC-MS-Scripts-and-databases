"""Read-only Stage 2 assessment of same-name candidates using Stage 1 membership."""
import csv
import math
from collections import defaultdict
from pathlib import Path

FIELDS = ["GlobalFeatureID_1", "GlobalFeatureID_2", "sample", "screen", "reason",
          "scan_1", "scan_2", "gap_seconds", "common_ions", "spectrum_cosine",
          "joint_valley_ratio", "profile_overlap", "fit_cosines_1", "fit_cosines_2",
          "better_fit_GF"]


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle)


def lookup(folder, needed):
    """Use the explicit block-to-global trace only. Never match a peak by area alone."""
    mapping = defaultdict(set)
    for r in rows(folder / "02_block_feature_to_global_feature_map.csv"):
        mapping[r["block_feature_id"]].add(r["GlobalFeatureID"])
    hits = defaultdict(list)
    for table in sorted(folder.glob("*/within_rt_peaks.csv")):
        block = table.parent
        wanted = {}
        for r in rows(table):
            ids = mapping[r["block_feature_id"]]
            if len(ids) == 1:
                key = next(iter(ids)), r["sample"]
                if key in needed:
                    wanted.setdefault((r["sample"], r["peak_id"]), []).append((key, r))
        if not wanted:
            continue
        paths = defaultdict(list)
        for r in rows(block / f"selected_sample_list_{block.name}.csv"):
            path = Path(r["cdf_file"])
            paths[path.stem].append(path)
        for raw in rows(block / f"deconvolved_peaks_{block.name}.csv"):
            for key, trace in wanted.get((raw["sample"], raw["ID"]), ()):
                if len(paths[key[1]]) == 1:
                    hits[key].append((paths[key[1]][0], trace, raw))
    return hits


def cosine(x, y):
    denom = math.hypot(*x) * math.hypot(*y)
    if not denom:
        raise ValueError("missing signal")
    return sum(a*b for a, b in zip(x, y)) / denom


def spectrum(raw):
    peaks = {int(float(k)): float(v) for k, v in
             (token.split(",") for token in raw["Spectra"].split())}
    if not peaks or not all(math.isfinite(x) and x >= 0 for x in peaks.values()) or not max(peaks.values()):
        raise ValueError("invalid spectrum")
    high = max(peaks.values())
    return {k: v/high for k, v in peaks.items()}


def profile(raw, times, scan):
    """Match original eRah grid coordinates, retaining gaps in the fitted profile."""
    result = {}
    period = times[10] - times[9]
    for token in raw["Profile"].split():
        x, y = map(float, token.split(","))
        pos = (x*60-times[0])/period
        j = round(pos)
        if (abs(pos-j) > .001 or not 1 <= j <= len(times) or j in result
                or not math.isfinite(y) or y < 0):
            raise ValueError("invalid profile grid")
        result[j] = y
    if result.get(scan, 0) < .999:
        raise ValueError("unverified apex")
    return {j: y*float(raw["Peak Height"]) for j, y in result.items()}


def measure(v, times, records, row):
    import numpy as np
    scans = [int(t["scan"]) for _, t, _ in records]
    if len(times) < 11 or not np.isfinite(times).all() or not (np.diff(times) > 0).all():
        raise ValueError("invalid acquisition times")
    for n, (_, trace, raw) in zip(scans, records):
        if (trace["clock"] != "cdf_grid" or not 1 <= n <= len(times)
                or not math.isclose(times[n-1], 60*float(trace["cdf_min"]), abs_tol=.0001)
                or float(raw["Area"]) != float(trace["area"])):
            raise ValueError("scan or area mismatch")
    lo, hi = sorted(scans)
    row.update(scan_1=scans[0], scan_2=scans[1], gap_seconds=round(times[hi-1]-times[lo-1], 6))
    a, b = [spectrum(raw) for _, _, raw in records]
    union = sorted(a.keys() | b.keys())
    row["spectrum_cosine"] = round(cosine([a.get(k, 0) for k in union], [b.get(k, 0) for k in union]), 6)
    common = {k: min(a[k], b[k]) for k in a.keys() & b.keys() if min(a[k], b[k]) > 0}
    ions = sorted(common, key=lambda k: (-common[k], k))[:2]
    row["common_ions"] = ";".join(map(str, ions))
    if len(ions) < 2:
        raise ValueError("fewer than two shared ions")
    fa, fb = [profile(raw, times, n) for n, (_, _, raw) in zip(scans, records)]
    grid = sorted(fa.keys() | fb.keys())
    x, y = [[f.get(j, 0) for j in grid] for f in (fa, fb)]
    overlap = sum(map(min, x, y))/min(sum(x), sum(y))
    row["profile_overlap"] = round(overlap, 6)
    raw_eic = {}
    for j in sorted(set(grid) | set(range(lo,hi+1))):
        start, length = int(v["scan_index"][j-1]), int(v["point_count"][j-1])
        if start < 0 or length < 0 or start + length > v["mass_values"].shape[0]:
            raise ValueError("invalid scan bounds")
        sl = slice(start,start+length)
        mz = np.rint(v["mass_values"][sl])
        heights = v["intensity_values"][sl]
        if len(heights) != length or not np.isfinite(mz).all() or not np.isfinite(heights).all() or np.any(heights < 0):
            raise ValueError("invalid raw signal")
        raw_eic[j] = np.array([heights[mz==k].sum(dtype=float) for k in ions])
    observed = np.array([raw_eic[k] for k in grid]).T
    fx, fy = [[cosine(f, z) for z in observed] for f in (x,y)]
    row.update(fit_cosines_1=";".join(f"{c:.6f}" for c in fx),
               fit_cosines_2=";".join(f"{c:.6f}" for c in fy))
    low = np.minimum(raw_eic[lo],raw_eic[hi])
    if np.any(low <= 0):
        raise ValueError("missing ion at marked scan")
    if hi-lo >= 2:
        valley = min(max(raw_eic[j]/low) for j in range(lo+1,hi))
        row["joint_valley_ratio"] = round(valley, 6)
        if valley < .5 and not overlap:
            row.update(screen="separate_signals", reason="two-ion valley and disjoint profiles")
        else:
            row.update(screen="review", reason="inspect unresolved valley or profile overlap")
    elif overlap:
        row.update(screen="overlap_review", reason="same or adjacent scans with overlapping fits")
        if all(i > j for i,j in zip(fx,fy)):
            row["better_fit_GF"] = row["GlobalFeatureID_1"]
        elif all(i < j for i,j in zip(fx,fy)):
            row["better_fit_GF"] = row["GlobalFeatureID_2"]
    else:
        row.update(screen="review", reason="insufficient temporal resolution")


def assess(templates, folder):
    """No effect on identification, grouping or area. Missing evidence stays visible."""
    output = []
    requests = defaultdict(list)
    needed = set()
    for t in templates:
        row = {k: t[k] for k in FIELDS[:3]}
        output.append(row)
        if not t["sample"]:
            row.update(screen="alignment_review", reason="no shared sample; verify alignment independently")
            continue
        row.update(screen="unavailable", reason="no verified Stage 1 membership")
        needed.update((t[f"GlobalFeatureID_{j}"],t["sample"]) for j in (1,2))
    if not needed or not folder or not folder.is_dir():
        return output
    errors = (OSError, ValueError, IndexError, TypeError, KeyError, OverflowError, ZeroDivisionError, csv.Error)
    try:
        from scipy.io import netcdf_file
        hits = lookup(folder, needed)
    except (ImportError,) + errors as exc:
        for r in output:
            if r["sample"]:
                r["reason"] = f"unavailable membership or CDF reader ({type(exc).__name__})"
        return output
    for row, t in zip(output, templates):
        if not t["sample"]:
            continue
        try:
            records = []
            for j in (1,2):
                candidates = hits[t[f"GlobalFeatureID_{j}"],t["sample"]]
                if len(candidates) != 1 or float(candidates[0][1]["area"]) != float(t[f"area_{j}"]):
                    raise ValueError("missing, multiple or inconsistent source peaks")
                records.append(candidates[0])
            if records[0][0] != records[1][0]:
                raise ValueError("different source files")
            requests[records[0][0]].append((records,row))
        except errors as exc:
            row["reason"] = str(exc)
    for path,jobs in requests.items():
        try:
            with netcdf_file(path,"r",mmap=True) as nc:
                clock = nc.variables["scan_acquisition_time"]
                unit = getattr(clock,"units",b"s")
                if isinstance(unit,bytes):
                    unit = unit.decode()
                if unit.lower().strip() not in {"s","sec","second","seconds"}:
                    raise ValueError("nonsecond time units")
                times = clock[:].astype(float)
                del clock
                for records,row in jobs:
                    try:
                        measure(nc.variables,times,records,row)
                    except errors as exc:
                        row.update(screen="unavailable", reason=str(exc))
        except errors as exc:
            for _,row in jobs:
                row.update(screen="unavailable", reason=f"CDF read failed ({type(exc).__name__})")
    return output


def check_separation(screen, merges):
    """One resolved sample vetoes collapsing the pair throughout the matrix."""
    protected = {(r["GlobalFeatureID_1"],r["GlobalFeatureID_2"])
                 for r in screen if r["screen"] == "separate_signals"}
    for r in merges:
        key = r["GlobalFeatureID_1"],r["GlobalFeatureID_2"]
        if key in protected:
            raise ValueError(f"Separate raw signals for {key}. Keep the pair separate and review alignment.")
