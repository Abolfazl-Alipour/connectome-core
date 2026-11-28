"""Review-response fix 4a (apply): replace the off-criticality
alpha_err_pct_vs_exact / tau_err_pct_vs_exact columns in
our_pipeline_control_results.csv with the own-sigma values from
exact_targets_offcrit.csv (HOSTILE_REVIEW_R1.md objection 12).

The old values were errors against the CRITICAL exact target and are
meaningless for sigma 0.9/1.1 rows (sub alpha +48-54% was the
headline error). Only off-criticality sim rows change; critical,
sample and monkey rows are untouched. A backup is kept as
our_pipeline_control_results.pre_review_response.csv.
"""
import csv
import os
import shutil

BASE = "/home/reza/zfs-1tb/connectome-neurotycho"
OUTDIR = os.path.join(BASE, "our_pipeline_control")


def main():
    csv_path = os.path.join(OUTDIR, "our_pipeline_control_results.csv")
    bak_path = os.path.join(
        OUTDIR, "our_pipeline_control_results.pre_review_response.csv")
    if not os.path.exists(bak_path):
        shutil.copyfile(csv_path, bak_path)
        print(f"backup written: {bak_path}", flush=True)
    with open(os.path.join(OUTDIR, "exact_targets_offcrit.csv")) as f:
        fixes = {(r["sigma"], r["path"], r["seed"], r["front_end"]): r
                 for r in csv.DictReader(f)}
    with open(csv_path) as f:
        rows = list(csv.DictReader(f))
        fields = list(rows[0].keys()) if rows else []
    # re-read header from the file to preserve column order
    with open(csv_path) as f:
        fields = next(csv.reader(f))
    changed = 0
    for r in rows:
        key = (r["sigma"], r["path"], r["seed"], r["front_end"])
        if key in fixes:
            fx = fixes[key]
            old_a, old_t = r["alpha_err_pct_vs_exact"], r["tau_err_pct_vs_exact"]
            r["alpha_err_pct_vs_exact"] = fx["alpha_err_pct_vs_own_sigma"]
            r["tau_err_pct_vs_exact"] = fx["tau_err_pct_vs_own_sigma"]
            changed += 1
            print(f"{key}: alpha {old_a} -> "
                  f"{fx['alpha_err_pct_vs_own_sigma']}, tau {old_t} -> "
                  f"{fx['tau_err_pct_vs_own_sigma']}", flush=True)
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c) for c in fields})
    print(f"UPDATED {csv_path}: {changed} off-criticality rows, "
          f"{len(rows)} rows total", flush=True)


if __name__ == "__main__":
    main()
