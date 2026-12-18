"""Phase 5: group / condition statistics on band-power outputs.

Input: a manifest CSV with columns  subject,group,result_dir
where each result_dir is a finished pipeline output folder (it must contain
tables/band_power.csv). For paired designs add a 'condition' column instead of
'group' and give one row per subject x condition.

For every band x (global | region | channel) the script reports
  * descriptive statistics per group
  * the test statistic and p-value  (Welch t, Mann-Whitney U, paired t, Wilcoxon)
  * an effect size with 95 % CI     (Hedges' g for independent groups,
                                      d_z for paired designs; rank-biserial r
                                      for the rank tests)
  * p-values corrected across all tests in the family (BH-FDR by default)

Sleep outputs (run_sleep.py) are compared with --source sleep, which reads
tables/group_features.csv (architecture, stage band power, spindle/slow-wave/REM
metrics). Give the pre-specified features with --features so that the
correction family is the hypothesis set, not every available number.

CLI: python group_statistics.py manifest.csv --out OUTDIR [--measure log10_absolute]
       [--level region] [--test welch] [--correction fdr_bh]
     python group_statistics.py manifest.csv --out OUTDIR --source sleep \
       --features pct_tst_R spindles_density_per_min --test welch
"""
from __future__ import annotations

import argparse
import csv
import json
import traceback
import sys
from collections import defaultdict
from pathlib import Path
from typing import Annotated, Literal

import numpy as np
from pydantic import Field, ValidationError, model_validator
from scipy import stats

from _common import (
    ReportConfig,
    SkillError,
    _Strict,
    Provenance,
    prepare_output_dir,
    safe_output_path,
    save_figure,
    write_json,
)


class StatsConfig(_Strict):
    # resting: tables/band_power.csv from run_pipeline.py
    # sleep:   tables/group_features.csv from run_sleep.py (architecture, stage
    #          band power, spindle / slow-wave / REM metrics)
    source: Literal["resting", "sleep"] = "resting"
    measure: Literal["log10_absolute", "relative", "absolute_uv2"] = "log10_absolute"
    level: Literal["global", "region", "channel"] = "region"
    test: Literal["welch", "mannwhitney", "paired_t", "wilcoxon"] = "welch"
    correction: Literal["fdr_bh", "holm", "bonferroni", "none"] = "fdr_bh"
    alpha: float = Field(default=0.05, gt=0, lt=0.5)
    min_n_per_group: int = Field(default=3, ge=2)
    # sleep only, required: the pre-specified features that form the correction
    # family. Testing every column of group_features.csv (which holds the same
    # power as abs_, log10_abs_ and rel_) would inflate the family and invite
    # fishing, so there is no "all features" default.
    features: list[Annotated[str, Field(pattern=r"^[A-Za-z0-9_().+]{1,80}$")]] | None = None

    @model_validator(mode="after")
    def _sleep_rules(self) -> "StatsConfig":
        if self.source == "sleep" and self.level == "region":
            raise ValueError("for source=sleep, level must be 'global' or 'channel'")
        if self.source == "resting" and self.features is not None:
            raise ValueError("features applies to source=sleep only")
        if self.source == "sleep" and not self.features:
            raise ValueError("for source=sleep, list the pre-specified features (--features ...); "
                             "names are in any tables/group_features.csv")
        return self


TABLE = {"resting": "band_power.csv", "sleep": "group_features.csv"}


def read_manifest(path: Path, source: str = "resting") -> list[dict]:
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise SkillError("manifest is empty")
    cols = set(rows[0])
    if not {"subject", "result_dir"} <= cols or not ({"group"} & cols or {"condition"} & cols):
        raise SkillError("manifest needs columns subject, result_dir and group (or condition)")
    design = "paired" if "condition" in cols else "independent"
    seen: dict = {}
    for r in rows:
        r["_factor"] = r.get("group") or r.get("condition")
        r["_design"] = design
        key = (r["subject"], r["_factor"])
        if key in seen:
            raise SkillError(f"subject {r['subject']!r} appears twice in {r['_factor']!r}")
        seen[key] = True
        d = Path(r["result_dir"]).expanduser()
        if not d.is_absolute():
            d = (path.parent / d)
        d = d.resolve()
        if not (d / "tables" / TABLE[source]).is_file():
            runner = "run_sleep.py" if source == "sleep" else "run_pipeline.py"
            raise SkillError(f"{d} has no tables/{TABLE[source]} (run {runner} first)")
        r["_dir"] = d
    if design == "independent":
        multi = sorted(s for s in {s for s, _ in seen} if sum(1 for t, _ in seen if t == s) > 1)
        if multi:
            raise SkillError(f"subjects in more than one group: {multi}; groups must be independent "
                             "(use a 'condition' column and a paired test for repeated measures)")
    return rows


def collect_sleep(rows: list[dict], level: str, features: list[str] | None) -> dict:
    """-> {(feature, unit): {factor_level: {subject: value}}}. Channel-level
    features are averaged over channels for level='global'."""
    out: dict = defaultdict(lambda: defaultdict(dict))
    seen = set()
    channel_sets: dict = {}
    for r in rows:
        with open(r["_dir"] / "tables" / "group_features.csv", newline="") as fh:
            fs = list(csv.DictReader(fh))
        agg: dict = defaultdict(list)
        chans: dict = defaultdict(list)
        for f in fs:
            seen.add(f["feature"])
            if features is not None and f["feature"] not in features:
                continue
            unit = "all" if level == "global" else f["level"]
            agg[(f["feature"], unit)].append(float(f["value"]))
            chans[(f["feature"], unit)].append(f["level"])
        for key, vals in agg.items():
            out[key][r["_factor"]][r["subject"]] = float(np.mean(vals))
            ch = tuple(sorted(chans[key]))
            if level == "global" and ch != ("global",):
                prev = channel_sets.setdefault(key[0], ch)
                if prev != ch:
                    raise SkillError(
                        f"feature {key[0]!r} was measured on different channels in different recordings "
                        f"({list(prev)} vs {list(ch)}); a global average would mix derivations. Re-run with "
                        "the same --eeg channels for everyone, or use --level channel")
    if features is not None:
        unknown = sorted(set(features) - seen)
        if unknown:
            raise SkillError(f"features not found in any group_features.csv: {unknown}")
    return out


def collect(rows: list[dict], measure: str, level: str) -> dict:
    """-> {(band, unit): {factor_level: {subject: value}}}"""
    out: dict = defaultdict(lambda: defaultdict(dict))
    for r in rows:
        with open(r["_dir"] / "tables" / "band_power.csv", newline="") as fh:
            bp = list(csv.DictReader(fh))
        agg: dict = defaultdict(list)
        for b in bp:
            unit = {"global": "all", "region": b["region"] or "unassigned", "channel": b["channel"]}[level]
            agg[(b["band"], unit)].append(float(b[measure]))
        for key, vals in agg.items():
            out[key][r["_factor"]][r["subject"]] = float(np.mean(vals))
    return out


def hedges_g(a, b):
    na, nb = len(a), len(b)
    sp = np.sqrt(((na - 1) * np.var(a, ddof=1) + (nb - 1) * np.var(b, ddof=1)) / (na + nb - 2))
    d = (np.mean(a) - np.mean(b)) / sp if sp > 0 else np.nan
    j = 1 - 3 / (4 * (na + nb) - 9)
    g = d * j
    se = np.sqrt((na + nb) / (na * nb) + g**2 / (2 * (na + nb)))
    return float(g), [float(g - 1.96 * se), float(g + 1.96 * se)]


def d_z(diff):
    n = len(diff)
    sd = np.std(diff, ddof=1)
    d = np.mean(diff) / sd if sd > 0 else np.nan
    se = np.sqrt(1 / n + d**2 / (2 * n))
    return float(d), [float(d - 1.96 * se), float(d + 1.96 * se)]


def correct(p: np.ndarray, method: str) -> np.ndarray:
    p = np.asarray(p, float)
    if method == "none" or p.size == 0:
        return p
    if method == "bonferroni":
        return np.minimum(p * p.size, 1)
    if method == "fdr_bh":
        return stats.false_discovery_control(p, method="bh")
    order = np.argsort(p)  # holm
    adj = np.empty_like(p)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, (p.size - rank) * p[i])
        adj[i] = min(run, 1.0)
    return adj


def run_stats(rows: list[dict], cfg: StatsConfig, prov: Provenance | None = None) -> dict:
    prov = prov or Provenance()
    if cfg.source == "sleep":
        data, key = collect_sleep(rows, cfg.level, cfg.features), "feature"
    else:
        data, key = collect(rows, cfg.measure, cfg.level), "band"
    levels = sorted({r["_factor"] for r in rows})
    if len(levels) != 2:
        raise SkillError(f"exactly two groups/conditions are supported, found {levels}")
    A, B = levels
    paired = cfg.test in ("paired_t", "wilcoxon")
    design = rows[0].get("_design")
    if design == "paired" and not paired:
        raise SkillError("the manifest has a 'condition' column (repeated measures); use --test paired_t or wilcoxon")
    if design == "independent" and paired:
        raise SkillError("the manifest has a 'group' column (independent groups); use --test welch or mannwhitney")
    results = []
    for (band, unit), by in sorted(data.items()):
        a_d, b_d = by.get(A, {}), by.get(B, {})
        if paired:
            subs = sorted(set(a_d) & set(b_d))
            a = np.array([a_d[s] for s in subs])
            b = np.array([b_d[s] for s in subs])
        else:
            a, b = np.array(list(a_d.values())), np.array(list(b_d.values()))
        if min(len(a), len(b)) < cfg.min_n_per_group:
            continue
        if cfg.test == "welch":
            st, p = stats.ttest_ind(a, b, equal_var=False)
            es, ci = hedges_g(a, b)
            es_name = "hedges_g"
        elif cfg.test == "mannwhitney":
            st, p = stats.mannwhitneyu(a, b, alternative="two-sided")
            es, ci, es_name = float(2 * st / (len(a) * len(b)) - 1), None, "rank_biserial_r"
        elif cfg.test == "paired_t":
            st, p = stats.ttest_rel(a, b)
            es, ci = d_z(a - b)
            es_name = "d_z"
        else:
            res = stats.wilcoxon(a, b)
            st, p = res.statistic, res.pvalue
            # matched-pairs rank-biserial r = (W+ - W-) / (W+ + W-), zero differences
            # dropped (as in the default Wilcoxon 'wilcox' zero method); Kerby (2014)
            dif = (a - b)[(a - b) != 0]
            rk = stats.rankdata(np.abs(dif))
            es = float((rk[dif > 0].sum() - rk[dif < 0].sum()) / rk.sum()) if rk.size else 0.0
            ci, es_name = None, "matched_pairs_rank_biserial_r"
        results.append({
            key: band, "unit": unit, "n_" + A: len(a), "n_" + B: len(b),
            "mean_" + A: float(np.mean(a)), "sd_" + A: float(np.std(a, ddof=1)),
            "mean_" + B: float(np.mean(b)), "sd_" + B: float(np.std(b, ddof=1)),
            "statistic": float(st), "p": float(p), "effect_size": es, "effect_size_name": es_name,
            "effect_size_ci95": ci,
        })
    if not results:
        raise SkillError("no comparison had enough subjects per group")
    padj = correct(np.array([r["p"] for r in results]), cfg.correction)
    for r, q in zip(results, padj):
        r["p_adj"] = float(q)
        r["significant"] = bool(q < cfg.alpha)
    family = (f"all bands x {cfg.level} units" if cfg.source == "resting" else
              f"{'selected' if cfg.features else 'all'} sleep features x {cfg.level} units")
    out = {"design": {"groups": [A, B], "contrast": f"{A} - {B}", "paired": paired, **cfg.model_dump(),
                      "n_tests": len(results), "family": family},
           "results": results}
    prov.step("statistics", cfg.model_dump(), n_tests=len(results),
              n_significant=int(sum(r["significant"] for r in results)))
    return out


def plot_effects(res: dict, out_dir: Path, rcfg: ReportConfig):
    import matplotlib.pyplot as plt

    rs = res["results"]
    labels = [f"{r.get('band', r.get('feature'))} · {r['unit']}" for r in rs]
    es = np.array([r["effect_size"] for r in rs])
    fig, ax = plt.subplots(figsize=(6, 0.28 * len(rs) + 1.2), constrained_layout=True)
    y = np.arange(len(rs))
    for i, r in enumerate(rs):
        c = "#c0392b" if r["significant"] else "#5b7fa6"
        if r["effect_size_ci95"]:
            ax.plot(r["effect_size_ci95"], [i, i], color=c, lw=1.5)
        ax.plot(es[i], i, "o", color=c, ms=4)
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(y, labels, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel(f"{rs[0]['effect_size_name']}  ({res['design']['contrast']})")
    ax.set_title(f"Effect sizes; red = {res['design']['correction']}-adjusted p < {res['design']['alpha']}", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    return save_figure(fig, out_dir, "group_effect_sizes", rcfg)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("manifest")
    ap.add_argument("--out", required=True)
    ap.add_argument("--source", default="resting", choices=["resting", "sleep"])
    ap.add_argument("--measure", default="log10_absolute")
    ap.add_argument("--level", help="global | region | channel (default: region, or global for sleep)")
    ap.add_argument("--features", nargs="+", help="sleep: pre-specified features forming the test family")
    ap.add_argument("--test", default="welch")
    ap.add_argument("--correction", default="fdr_bh")
    ap.add_argument("--overwrite", action="store_true")
    a = ap.parse_args(argv)
    try:
        level = a.level or ("global" if a.source == "sleep" else "region")
        cfg = StatsConfig(source=a.source, measure=a.measure, level=level, test=a.test,
                          correction=a.correction, features=a.features)
        man = Path(a.manifest).resolve()
        if man.suffix.lower() != ".csv" or not man.is_file():
            raise SkillError("manifest must be an existing .csv file")
        rows = read_manifest(man, cfg.source)
        out = prepare_output_dir(a.out, [r["_dir"] for r in rows], a.overwrite)
        prov = Provenance({"stats": cfg.model_dump(), "manifest": str(man)})
        prov.add_input(man)
        res = run_stats(rows, cfg, prov)
        p = safe_output_path(out, "group_statistics.csv", "tables")
        with open(p, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(res["results"][0]))
            w.writeheader()
            w.writerows(res["results"])
        plot_effects(res, out, ReportConfig())
        write_json(out, "group_statistics.json", res)
        prov.write(out)
    except (SkillError, ValidationError) as exc:  # bad input or parameters
        print(json.dumps({"error": str(exc)}))
        return 2
    except Exception as exc:  # unexpected, including a changed input: report, never hide
        print(json.dumps({"error": f"{type(exc).__name__}: {exc}", "traceback": traceback.format_exc()}))
        return 1
    sig = [r for r in res["results"] if r["significant"]]
    print(json.dumps({"n_tests": len(res["results"]), "significant": sig}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
