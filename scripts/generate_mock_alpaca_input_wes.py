"""Write the WES ALPACA input mocks: `<alpaca_wes_input>/<tumour_id>/ALPACA_input_table.csv` (msai_segments, 2026-11-24)
and `ci_table.csv` next to it (alpaca_ci, 2026-12-03: observed CN +/- 0.25).

Per tumour with a cp_table.csv in the mock, each sample's fractional allele CN on each ALPACA segment is the
clone mixture of the mock ALPACA output (`all_tumours_combined.csv` pred_CN_A/B weighted by the cp_table
proportions), plus a little deterministic noise, so the input is consistent with the output and the clone
proportions. Columns as ALPACA's input table: tumour_id, segment, sample, cpnA, cpnB. Deterministic.

  python scripts/generate_mock_alpaca_input_wes.py
"""

from __future__ import annotations

import csv
import random
from collections import defaultdict

from tx_data.paths import DEFAULT_MOCK_ROOT
from tx_data.sources import alt_root

ALPACA_IN = alt_root("alpaca_wes_input", DEFAULT_MOCK_ROOT)
ALPACA_OUT = alt_root("alpaca_wes_output", DEFAULT_MOCK_ROOT)


def main() -> None:
    rng = random.Random(20261124)
    cn: dict[str, dict[str, dict[str, tuple[int, int]]]] = defaultdict(lambda: defaultdict(dict))
    with open(ALPACA_OUT / "cohort_results" / "all_tumours_combined.csv") as fh:
        for r in csv.DictReader(fh):
            cn[r["tumour_id"]][r["segment"]][r["clone"]] = (int(r["pred_CN_A"]), int(r["pred_CN_B"]))
    n = 0
    for tdir in sorted(ALPACA_IN.iterdir()):
        cp_path = tdir / "cp_table.csv"
        if not cp_path.is_file() or tdir.name not in cn:
            continue
        with open(cp_path) as fh:
            rows = list(csv.reader(fh))
        samples, props = rows[0][:-1], {r[-1]: [float(x) for x in r[:-1]] for r in rows[1:]}
        out = ["tumour_id,segment,sample,cpnA,cpnB"]
        ci = ["segment,sample,lower_CI_A,upper_CI_A,lower_CI_B,upper_CI_B,tumour_id,ci_value"]
        for seg in sorted(cn[tdir.name], key=lambda s: (s.split("_")[0].zfill(2), int(s.split("_")[1]))):
            for i, s in enumerate(samples):
                a = sum(props[c][i] * cn[tdir.name][seg].get(c, (1, 1))[0] for c in props)
                b = sum(props[c][i] * cn[tdir.name][seg].get(c, (1, 1))[1] for c in props)
                a, b = (round(max(v + rng.uniform(-0.05, 0.05), 0.0), 4) for v in (a, b))
                out.append(f"{tdir.name},{seg},{s},{a},{b}")
                # ci_table.csv (alpaca_ci): a fixed-width interval around the observed CN, clipped at 0.
                lo_a, hi_a, lo_b, hi_b = (round(v, 4) for v in (max(a - 0.25, 0.0), a + 0.25,
                                                                 max(b - 0.25, 0.0), b + 0.25))
                ci.append(f"{seg},{s},{lo_a},{hi_a},{lo_b},{hi_b},{tdir.name},0.5")
        (tdir / "ALPACA_input_table.csv").write_text("\n".join(out) + "\n")
        (tdir / "ci_table.csv").write_text("\n".join(ci) + "\n")
        n += 1
    print(f"wrote ALPACA_input_table.csv for {n} WES mock tumours under {ALPACA_IN}")
    write_ci_modified_report(cn)
    write_all_solutions(cn)


def write_all_solutions(cn: dict) -> None:
    """`<alpaca_wes_output>/all_solutions/<t>/all_solutions/{all_<t>.csv, <t>_elbow_table.csv}` (alpaca_all_solutions,
    alpaca_elbow; 2026-12-03). Two complexities per segment: the ALPACA output (selected, D 0.62) and a worse
    alternative with allele A one higher in every non-first clone (D 1.85)."""
    n = 0
    for t in sorted(cn):
        d = ALPACA_OUT / "all_solutions" / t / "all_solutions"
        d.mkdir(parents=True, exist_ok=True)
        sol = ["clone,pred_CN_A,pred_CN_B,allowed_complexity,tumour_id,segment"]
        elbow = ["segment,allowed_complexity,D_score,selected_by_s_type"]
        for seg in sorted(cn[t]):
            clones = sorted(cn[t][seg], key=lambda c: int(c.removeprefix("clone")) if c.startswith("clone") else 0)
            for i, c in enumerate(clones):
                a, b = cn[t][seg][c]
                sol.append(f"{c},{a + (1 if i else 0)},{b},4,{t},{seg}")
            for c in clones:
                a, b = cn[t][seg][c]
                sol.append(f"{c},{a},{b},6,{t},{seg}")
            elbow += [f"{seg},4,1.85,", f"{seg},6,0.62,6"]
        (d / f"all_{t}.csv").write_text("\n".join(sol) + "\n")
        (d / f"{t}_elbow_table.csv").write_text("\n".join(elbow) + "\n")
        n += 1
    print(f"wrote all_solutions + elbow tables for {n} WES mock tumours under {ALPACA_OUT / 'all_solutions'}")


def write_ci_modified_report(cn: dict) -> None:
    """`<alpaca_wes_output>/reports/ci_modified_report.csv` (alpaca_ci_modified_report, 2026-12-03): the first
    segment of every other mock tumour, first sample of its cp_table, allele A widened to min_ci 1.2."""
    rows = ["tumour_id,segment,affected_sample,affected_allele,min_ci,timestamp,source_file"]
    for i, tdir in enumerate(sorted(d for d in ALPACA_IN.iterdir() if (d / "cp_table.csv").is_file())):
        if i % 2 or tdir.name not in cn:
            continue
        with open(tdir / "cp_table.csv") as fh:
            sample = next(csv.reader(fh))[0]
        seg = sorted(cn[tdir.name])[0]
        rows.append(f"{tdir.name},{seg},{sample},A,1.2,2026-12-03T00:00:00,mock")
    out = ALPACA_OUT / "reports" / "ci_modified_report.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(rows) + "\n")
    print(f"wrote {out} ({len(rows) - 1} rows)")


if __name__ == "__main__":
    main()
