"""Whole-brain replication gate (fix2, hostile review 6.2 item 11).
Compares wholebrain_results.csv (coherence, primary, MNE filter) against
Varley Table 1 (excluding the duplicated 719KT ketamine row, which is an
exact copy of its awake row and is not a replication target).
PASS if |tau - varley_tau| <= 0.3 AND |alpha - varley_alpha| <= 0.5 for
every day/condition. Writes gate_results.csv. Exits 0 on PASS, 1 on FAIL.
run_beast.sh stops the run on FAIL: no subnet number is quoted if the
pipeline does not reproduce Varley's whole-brain numbers.
Usage: python3 scripts/check_gate.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'outputs')

VARLEY = {  # (day, condition) -> (tau, alpha)
    ('20120813KT', 'awake'): (2.709, 4.422),
    ('20120813KT', 'ketamine'): (2.225, 3.007),
    ('20120802PF', 'awake'): (2.484, 4.783),
    ('20120802PF', 'propofol'): (2.295, 3.407),
    ('20120730PF', 'awake'): (2.834, 3.679),
    ('20120730PF', 'propofol'): (2.299, 2.446),
    ('20120719KT', 'awake'): (2.93, 4.029),
}
TAU_TOL = 0.3
ALPHA_TOL = 0.5


def main():
    p = os.path.join(OUT, 'wholebrain_results.csv')
    if not os.path.exists(p):
        print('GATE FAIL: wholebrain_results.csv missing')
        return 1
    wb = pd.read_csv(p)
    w = wb[(wb['raster'] == 'coherence') & (wb['kind'] == 'primary')]
    rows, ok_all = [], True
    for (day, cond), (vtau, valpha) in sorted(VARLEY.items()):
        sub = w[(w['day'] == day) & (w['condition'] == cond)]
        if sub.empty:
            rows.append(dict(day=day, condition=cond, varley_tau=vtau, varley_alpha=valpha,
                             tau=np.nan, alpha=np.nan, tau_diff=np.nan, alpha_diff=np.nan,
                             gate='FAIL (no row)'))
            ok_all = False
            continue
        tau = float(sub['size_tau'].iloc[0]); alpha = float(sub['dur_tau'].iloc[0])
        dt, da = abs(tau - vtau), abs(alpha - valpha)
        passed = (dt <= TAU_TOL) and (da <= ALPHA_TOL) and bool(sub['size_accepted'].iloc[0])
        ok_all = ok_all and passed
        rows.append(dict(day=day, condition=cond, varley_tau=vtau, varley_alpha=valpha,
                         tau=tau, alpha=alpha, tau_diff=dt, alpha_diff=da,
                         size_p=float(sub['size_p'].iloc[0]), size_accepted=bool(sub['size_accepted'].iloc[0]),
                         gate='PASS' if passed else 'FAIL'))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, 'gate_results.csv'), index=False)
    print(df.to_string(index=False))
    print('GATE', 'PASS' if ok_all else 'FAIL',
          f'(tau tol {TAU_TOL}, alpha tol {ALPHA_TOL}; 719KT ketamine row excluded as a published-table duplicate)')
    return 0 if ok_all else 1


if __name__ == '__main__':
    raise SystemExit(main())
