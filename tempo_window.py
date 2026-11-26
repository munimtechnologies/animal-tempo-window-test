#!/usr/bin/env python3
# Copyright 2026 Munim, Inc. (MV2). Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Made with AI agents working in MV2's name; not yet checked by a human expert.
"""Calibrated window test of the 'widespread ~2 Hz animal communication tempo'
(Amichay, Balasubramanian & Abrams 2026, PLoS Biol e3003735). See PREREG.md.

Standard library only. Data: Zenodo 10.5281/zenodo.19069908 (CC BY 4.0), downloaded at run time.
"""
import argparse
import bisect
import hashlib
import io
import json
import math
import os
import random
import re
import statistics
import sys
import urllib.request
import zipfile

RECORD = "19069908"
API = "https://zenodo.org/api/records/" + RECORD
ZIP_NAME = "xenocanto.zip"
ZIP_URL = API + "/files/" + ZIP_NAME + "/content"
BAND = (0.5, 4.0)
SEED = 20261126
MIN_INTERVALS = 5
MAX_CV = 0.25
MIN_N = 40
ALPHA = 0.05
C0 = 1.0 - 5.0 * math.log(1.2)  # integral of the detection weight over ln f between 5/W and 6/W
PAPER_MEDIAN = 3.45
PAPER_MU = 1.1
PAPER_SIGMA = 0.90
FIXED_U = [10.0, 15.0, 20.0, 30.0]
GROUP_KEYS = [("grasshopper", "grasshoppers"), ("mammal", "land mammals"), ("bird", "birds"),
              ("frog", "frogs"), ("bat", "bats")]
FORECASTS = {"P1": 0.60, "P2": 0.75, "P3": 0.70, "P4": 0.55, "P5": 0.70, "P6": 0.55, "P7": 0.45,
             "P8": 0.60, "P9": 0.60, "P10": 0.80, "P11": 0.40, "P12": 0.70}


# ---------------------------------------------------------------- parsing

def parse_times(text):
    """Onset times: first numeric field of every row, sorted. Unparseable rows are skipped."""
    times = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        first = re.split(r"[,;\t ]+", line)[0].strip().strip('"')
        try:
            t = float(first)
        except ValueError:
            continue
        if math.isfinite(t):
            times.append(t)
    return sorted(times)


def ioi_stats(times):
    if len(times) < 2:
        return None
    iois = [b - a for a, b in zip(times, times[1:])]
    m = sum(iois) / len(iois)
    if m <= 0:
        return None
    sd = statistics.stdev(iois) if len(iois) > 1 else 0.0
    return {"n_onsets": len(times), "n_intervals": len(iois), "mean_ioi": m, "sd_ioi": sd,
            "cv": sd / m, "tempo_hz": 1.0 / m, "t_first": times[0], "t_last": times[-1]}


def is_isochronous(st):
    return st is not None and st["n_intervals"] >= MIN_INTERVALS and st["cv"] <= MAX_CV


def table_column(text):
    """Positive values of the first header column containing 'freq' or 'tempo', else None."""
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if len(lines) < 2:
        return None
    hdr = [h.strip().strip('"').lower() for h in re.split(r"[,;\t]", lines[0])]
    if any(("time" in h or "onset" in h or h in ("t", "s", "sec", "seconds")) for h in hdr):
        return None  # a click file with a header, not a summary table
    idx = next((i for i, h in enumerate(hdr) if "freq" in h or "tempo" in h), None)
    if idx is None:
        return None
    vals = []
    for ln in lines[1:]:
        parts = re.split(r"[,;\t]", ln)
        if idx < len(parts):
            try:
                v = float(parts[idx].strip().strip('"'))
            except ValueError:
                continue
            if math.isfinite(v) and v > 0:
                vals.append(v)
    return vals


def xc_id(path):
    m = re.search(r"XC\s*-?(\d+)", os.path.basename(path), re.I)
    return m.group(1) if m else None


def group_from_path(path):
    comps = [c.lower() for c in path.replace("\\", "/").split("/")[:-1]]
    for comp in comps:
        for key, name in GROUP_KEYS:
            if key in comp:
                return name
    return None


def load_zip(zbytes):
    """Return (report, recordings, table_values). Values are not printed in the report."""
    zf = zipfile.ZipFile(io.BytesIO(zbytes))
    members = sorted(i.filename for i in zf.infolist() if not i.is_dir())
    report = {"n_members": len(members),
              "members": [{"name": i.filename, "size": i.file_size} for i in zf.infolist()
                          if not i.is_dir()][:400],
              "extensions": {}}
    for m in members:
        ext = os.path.splitext(m)[1].lower()
        report["extensions"][ext] = report["extensions"].get(ext, 0) + 1
    table_values, table_files, clicks, seen = None, [], [], {}
    for m in members:
        base = os.path.basename(m)
        if "__MACOSX" in m or base.startswith("._"):
            continue
        ext = os.path.splitext(m)[1].lower()
        if ext not in (".csv", ".txt"):
            continue
        text = zf.read(m).decode("utf-8", errors="replace")
        col = table_column(text)
        if col is not None:
            table_files.append({"name": m, "n_values": len(col)})
            if table_values is None and len(col) >= MIN_N:
                table_values = col
            continue
        if ext != ".csv":
            continue
        times = parse_times(text)
        st = ioi_stats(times)
        if st is None:
            continue
        key = xc_id(m) or base
        if key in seen:
            seen[key] += 1
            continue
        seen[key] = 1
        st.update({"file": m, "xc": xc_id(m), "group": group_from_path(m),
                   "isochronous": is_isochronous(st)})
        clicks.append(st)
    report["table_files"] = table_files
    report["n_click_files"] = len(clicks)
    report["n_click_isochronous"] = sum(1 for c in clicks if c["isochronous"])
    report["n_duplicate_ids"] = sum(v - 1 for v in seen.values())
    report["allTdata_mat_present"] = any(m.lower().endswith("alltdata.mat") for m in members)
    return report, clicks, table_values


def window_from_clicks(recs):
    if not recs:
        return 10.0
    if max(r["t_last"] for r in recs) <= 10.5:
        return 10.0
    span = max(r["t_last"] - r["t_first"] for r in recs)
    return math.ceil(span * 10.0 - 1e-9) / 10.0


# ---------------------------------------------------------------- window null

def null_cdf(f, U, W):
    a, b = 5.0 / W, 6.0 / W
    U = max(U, b * 1.0001)
    Z = C0 + math.log(U / b)
    if f <= a:
        return 0.0
    if f >= U:
        return 1.0
    if f <= b:
        return (W * (f - a) - 5.0 * math.log(f / a)) / Z
    return (C0 + math.log(f / b)) / Z


def band_prob(U, W):
    return null_cdf(BAND[1], U, W) - null_cdf(BAND[0], U, W)


def detect_weight(f, W):
    return min(1.0, max(0.0, W * f - 5.0))


def null_draw(rng, U, W):
    la, lu = math.log(5.0 / W), math.log(max(U, 6.0 / W * 1.0001))
    while True:
        f = math.exp(rng.uniform(la, lu))
        w = detect_weight(f, W)
        if w >= 1.0 or rng.random() < w:
            return f


def lognormal_window_draw(rng, mu, sigma, U, W):
    while True:
        f = math.exp(rng.gauss(mu, sigma))
        if f > U:
            continue
        w = detect_weight(f, W)
        if w >= 1.0 or rng.random() < w:
            return f


def band_count(fs):
    return sum(1 for f in fs if BAND[0] <= f <= BAND[1])


def band_excess(fs, W):
    U = max(fs)
    k = band_count(fs)
    p0 = band_prob(U, W)
    return k - len(fs) * p0, k, p0


def ks_stat(fs, W):
    U = max(fs)
    xs = sorted(fs)
    n = len(xs)
    d = 0.0
    for i, f in enumerate(xs):
        g = null_cdf(f, U, W)
        d = max(d, (i + 1) / n - g, g - i / n)
    return d


def binom_upper(n, k, p):
    return min(1.0, sum(math.comb(n, j) * p ** j * (1 - p) ** (n - j) for j in range(k, n + 1)))


def upper_p(sorted_null, x):
    cnt = len(sorted_null) - bisect.bisect_left(sorted_null, x - 1e-12)
    return (1 + cnt) / (len(sorted_null) + 1)


def lower_p(sorted_null, x):
    cnt = bisect.bisect_right(sorted_null, x + 1e-12)
    return (1 + cnt) / (len(sorted_null) + 1)


# ---------------------------------------------------------------- groups

def avg_ranks(values):
    order = sorted(range(len(values)), key=lambda i: values[i])
    ranks = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = r
        i = j + 1
    return ranks


def kw_h(values, labels):
    ranks = avg_ranks(values)
    n = len(values)
    sums, counts = {}, {}
    for r, g in zip(ranks, labels):
        sums[g] = sums.get(g, 0.0) + r
        counts[g] = counts.get(g, 0) + 1
    return 12.0 / (n * (n + 1)) * sum(sums[g] ** 2 / counts[g] for g in sums) - 3.0 * (n + 1)


# ---------------------------------------------------------------- io

def fetch(url, timeout=300):
    req = urllib.request.Request(url, headers={"User-Agent": "mv2-research-job/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read()


def get_zip(data_dir, manifest):
    md5 = None
    try:
        rec = json.loads(fetch(API).decode("utf-8"))
        for f in rec.get("files", []):
            if f.get("key") == ZIP_NAME:
                cs = f.get("checksum", "")
                md5 = cs.split(":", 1)[1] if cs.startswith("md5:") else None
    except Exception as e:  # record API is optional; the md5 check is skipped if it fails
        manifest["api_error"] = repr(e)
    manifest["expected_md5"] = md5
    path = os.path.join(data_dir, ZIP_NAME)
    for attempt in range(2):
        if os.path.exists(path) and attempt == 0:
            data = open(path, "rb").read()
            manifest["cached"] = True
        else:
            data = fetch(ZIP_URL)
            with open(path, "wb") as fh:
                fh.write(data)
            manifest["cached"] = False
        got = hashlib.md5(data).hexdigest()
        manifest["md5"] = got
        manifest["bytes"] = len(data)
        if md5 is None or got == md5:
            manifest["md5_ok"] = md5 is not None
            return data
    raise RuntimeError("md5 mismatch after re-download")


def write_json(out_dir, name, obj):
    with open(os.path.join(out_dir, name), "w", encoding="utf-8") as fh:
        json.dump(obj, fh, indent=1, sort_keys=True)


# ---------------------------------------------------------------- analysis

def analyse(fs, W, groups, boot, power_sims, perm, seed=SEED):
    rng = random.Random(seed)
    n = len(fs)
    lf = [math.log(f) for f in fs]
    res = {"n": n, "W_seconds": W, "band_hz": list(BAND)}
    med = statistics.median(fs)
    mu, sd = statistics.mean(lf), statistics.stdev(lf)
    res["descriptive"] = {"median_hz": med, "min_hz": min(fs), "max_hz": max(fs),
                          "mean_ln": mu, "sd_ln": sd, "share_in_band": band_count(fs) / n,
                          "share_above_4hz": sum(1 for f in fs if f > BAND[1]) / n,
                          "share_below_0p5hz": sum(1 for f in fs if f < BAND[0]) / n}
    rep = (abs(med / PAPER_MEDIAN - 1) <= 0.10 and abs(mu - PAPER_MU) <= 0.1
           and abs(sd - PAPER_SIGMA) <= 0.1)
    res["R0"] = {"reading": "REPRODUCED" if rep else "NOT_REPRODUCED",
                 "median_within_10pct": abs(med / PAPER_MEDIAN - 1) <= 0.10}
    U = max(fs)
    D, k, p0 = band_excess(fs, W)
    ks = ks_stat(fs, W)
    Ds, KSs = [], []
    for _ in range(boot):
        sim = [null_draw(rng, U, W) for _ in range(n)]
        Ds.append(band_excess(sim, W)[0])
        KSs.append(ks_stat(sim, W))
    Ds.sort()
    KSs.sort()
    res["T1"] = {"U_hz": U, "band_count": k, "expected_share_p0": p0, "expected_count": n * p0,
                 "D": D, "p_upper": upper_p(Ds, D), "p_lower": lower_p(Ds, D), "bootstrap": boot,
                 "null_D_mean": sum(Ds) / boot}
    res["T2"] = {"ks": ks, "p": upper_p(KSs, ks), "null_ks_mean": sum(KSs) / boot}
    sens = []
    for Uf in FIXED_U:
        if Uf < U:
            sens.append({"U_hz": Uf, "skipped": "below observed maximum"})
            continue
        pf = band_prob(Uf, W)
        sens.append({"U_hz": Uf, "p0": pf, "expected_count": n * pf, "band_count": k,
                     "binom_p_upper": binom_upper(n, k, pf)})
    res["sensitivity_fixed_U"] = sens
    power = {}
    for name, (amu, asig) in {"A1_delta_pref_median2_sd0.5": (math.log(2.0), 0.5),
                              "A2_authors_fit_mu1.1_sd0.9": (PAPER_MU, PAPER_SIGMA)}.items():
        h1 = h2 = 0
        shares = []
        for _ in range(power_sims):
            sim = [lognormal_window_draw(rng, amu, asig, U, W) for _ in range(n)]
            d_, k_, _p = band_excess(sim, W)
            shares.append(k_ / n)
            if upper_p(Ds, d_) <= ALPHA:
                h1 += 1
            if upper_p(KSs, ks_stat(sim, W)) <= ALPHA:
                h2 += 1
        power[name] = {"T1": h1 / power_sims, "T2": h2 / power_sims,
                       "mean_share_in_band": sum(shares) / power_sims}
    res["power"] = power
    # groups
    lab = [g for g in groups]
    counts = {}
    for g in lab:
        if g is not None:
            counts[g] = counts.get(g, 0) + 1
    ok_groups = [g for g, c in counts.items() if c >= 3]
    if len(ok_groups) >= 2:
        idx = [i for i, g in enumerate(lab) if g in ok_groups]
        v = [lf[i] for i in idx]
        L = [lab[i] for i in idx]
        H = kw_h(v, L)
        ge = 0
        Lp = list(L)
        for _ in range(perm):
            rng.shuffle(Lp)
            if kw_h(v, Lp) >= H - 1e-12:
                ge += 1
        res["T3"] = {"available": True, "H": H, "p_perm": (1 + ge) / (perm + 1),
                     "groups": {g: {"n": counts[g],
                                    "median_hz": statistics.median([fs[i] for i in idx if lab[i] == g])}
                                for g in ok_groups}}
    else:
        res["T3"] = {"available": False, "group_counts": counts}
    # headline
    if res["T1"]["p_upper"] <= ALPHA:
        head = "PREFERRED_TEMPO_BEYOND_WINDOW"
    elif res["T2"]["p"] <= ALPHA:
        head = "NOT_FLAT_BUT_NO_DELTA_EXCESS"
    else:
        head = "WINDOW_EXPLAINS"
        a1 = power["A1_delta_pref_median2_sd0.5"]
        if a1["T1"] < 0.80 and a1["T2"] < 0.80:
            head += "_UNDERPOWERED"
    res["headline"] = head
    return res


def forecast_outcomes(res, loader_ok, W_from_clicks, source):
    o = {"P1": loader_ok}
    if loader_ok:
        d = res["descriptive"]
        o["P2"] = res["R0"]["median_within_10pct"]
        o["P3"] = d["max_hz"] >= 10.0
        o["P4"] = d["min_hz"] < 1.0
        o["P5"] = res["T1"]["p_upper"] > ALPHA
        o["P6"] = res["T2"]["p"] > ALPHA
        o["P7"] = res["headline"].startswith("WINDOW_EXPLAINS")
        o["P8"] = 0.50 <= d["share_in_band"] <= 0.70
        o["P9"] = res["power"]["A1_delta_pref_median2_sd0.5"]["T1"] >= 0.80
        o["P10"] = (W_from_clicks == 10.0) if source == "clicks" else None
        o["P11"] = res["T3"]["available"]
        o["P12"] = (res["T3"]["p_perm"] <= ALPHA) if res["T3"]["available"] else None
    scored = {k: v for k, v in o.items() if v is not None}
    brier = (sum((FORECASTS[k] - (1.0 if v else 0.0)) ** 2 for k, v in scored.items()) / len(scored)
             if scored else None)
    return {"outcomes": o, "forecasts": FORECASTS, "brier": brier, "n_scored": len(scored)}


def write_md(out_dir, res, fc, report):
    L = ["# RESULTS-TEMPO (job output; reading to follow in READING-TEMPO.md)", "",
         "Made with AI agents working in MV2's name; not yet checked by a human expert.", "",
         "Headline: **%s**" % res.get("headline", "LOADER_STOP"), ""]
    if "descriptive" in res:
        d, t1, t2 = res["descriptive"], res["T1"], res["T2"]
        L += ["- source: %s, n = %d, window W = %.1f s" % (res.get("source"), res["n"], res["W_seconds"]),
              "- median %.4f Hz, min %.4f, max %.4f; mean ln %.4f, SD ln %.4f; R0 %s" % (
                  d["median_hz"], d["min_hz"], d["max_hz"], d["mean_ln"], d["sd_ln"], res["R0"]["reading"]),
              "- share in 0.5-4 Hz %.4f (count %d); window null expects %.4f (U = %.4f Hz)" % (
                  d["share_in_band"], t1["band_count"], t1["expected_share_p0"], t1["U_hz"]),
              "- T1 D %.4f, p_upper %.4f, p_lower %.4f" % (t1["D"], t1["p_upper"], t1["p_lower"]),
              "- T2 KS %.4f, p %.4f" % (t2["ks"], t2["p"])]
        for k, v in res["power"].items():
            L.append("- power %s: T1 %.3f, T2 %.3f, mean share in band %.3f" % (
                k, v["T1"], v["T2"], v["mean_share_in_band"]))
        for s in res["sensitivity_fixed_U"]:
            if "skipped" in s:
                L.append("- fixed U %.0f Hz: skipped (%s)" % (s["U_hz"], s["skipped"]))
            else:
                L.append("- fixed U %.0f Hz: p0 %.4f, binomial p_upper %.4f" % (
                    s["U_hz"], s["p0"], s["binom_p_upper"]))
        if res["T3"]["available"]:
            L.append("- T3 Kruskal-Wallis H %.4f, permutation p %.4f" % (res["T3"]["H"], res["T3"]["p_perm"]))
            for g, v in sorted(res["T3"]["groups"].items()):
                L.append("  - %s: n %d, median %.4f Hz" % (g, v["n"], v["median_hz"]))
        else:
            L.append("- T3: groups not recoverable from the zip")
    L += ["", "Brier %s over %d forecasts; outcomes %s" % (
        ("%.4f" % fc["brier"]) if fc["brier"] is not None else "n/a", fc["n_scored"],
        json.dumps(fc["outcomes"], sort_keys=True))]
    with open(os.path.join(out_dir, "RESULTS-TEMPO.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--out-dir", default="/out")
    ap.add_argument("--boot", type=int, default=20000)
    ap.add_argument("--power-sims", type=int, default=2000)
    ap.add_argument("--perm", type=int, default=10000)
    args = ap.parse_args(argv)
    os.makedirs(args.out_dir, exist_ok=True)
    os.makedirs(args.data_dir, exist_ok=True)
    manifest = {"record": RECORD, "url": ZIP_URL}
    res, report, source, W = {}, {}, None, 10.0
    try:
        zbytes = get_zip(args.data_dir, manifest)
        report, clicks, table_values = load_zip(zbytes)
        iso = [c for c in clicks if c["isochronous"]]
        if len(iso) >= MIN_N:
            source, W = "clicks", window_from_clicks(iso)
            fs = [c["tempo_hz"] for c in iso]
            groups = [c["group"] for c in iso]
        elif table_values is not None and len(table_values) >= MIN_N:
            source, W, fs, groups = "table", 10.0, list(table_values), [None] * len(table_values)
        report["source"] = source
        report["W_seconds"] = W if source else None
    except Exception as e:
        report["error"] = repr(e)
    write_json(args.out_dir, "download_manifest.json", manifest)
    write_json(args.out_dir, "load_report.json", report)
    loader_ok = source is not None
    if loader_ok:
        if source == "clicks":
            with open(os.path.join(args.out_dir, "tempos.csv"), "w", encoding="utf-8") as fh:
                fh.write("file,xc,group,n_onsets,mean_ioi_s,cv,tempo_hz\n")
                for c in iso:
                    fh.write("%s,%s,%s,%d,%.6f,%.6f,%.6f\n" % (
                        c["file"].replace(",", "_"), c["xc"] or "", c["group"] or "",
                        c["n_onsets"], c["mean_ioi"], c["cv"], c["tempo_hz"]))
        res = analyse(fs, W, groups, args.boot, args.power_sims, args.perm)
        res["source"] = source
    else:
        res = {"headline": "LOADER_STOP"}
    fc = forecast_outcomes(res, loader_ok, W, source)
    res["forecast_grading"] = fc
    res["data_citation"] = ("Amichay, Balasubramanian & Abrams 2026, Zenodo "
                            "10.5281/zenodo.19069908 (CC BY 4.0)")
    write_json(args.out_dir, "results.json", res)
    write_md(args.out_dir, res, fc, report)
    print("headline:", res["headline"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
