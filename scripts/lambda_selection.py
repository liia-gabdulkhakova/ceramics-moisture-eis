"""Why lambda is fixed: the two automatic rules on the measured spectra.

For every spectrum with at least 40 points in its Lin-KK-valid window, lambda is chosen by
(a) real/imaginary cross-validation (Saccoccio et al. 2014) and (b) generalised cross-validation, and we count
how often the choice lands on the edge of the search grid or below 1e-4 (where gamma oscillates and spurious
peaks appear).  Output: results/lambda_selection.json.
"""
import sys, glob, pathlib, json
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import numpy as np
from eis import DRT
from eis.kk import valid_window
from eis.io import load

rows = []
for p in sorted(glob.glob(str(ROOT / "data/raw/*.csv"))):
    f, z = load(p)
    keep, _ = valid_window(f, z)
    if keep.sum() < 40:
        continue
    d = DRT(f[keep], z[keep])
    lam_reim = d.choose_lambda()
    grid_reim = d.lambda_scan[0]
    lam_gcv = d.choose_lambda_gcv()
    grid_gcv = d.gcv_scan[0]
    rows.append(dict(spectrum=pathlib.Path(p).stem, lam_reim=float(lam_reim), lam_gcv=float(lam_gcv),
                     reim_at_edge=bool(grid_reim is not None and (np.isclose(lam_reim, grid_reim[0]) or np.isclose(lam_reim, grid_reim[-1]))),
                     gcv_below_1e4=bool(lam_gcv < 1e-4)))
n = len(rows)
summary = dict(n_spectra=n,
               reim_at_grid_edge=sum(r["reim_at_edge"] for r in rows),
               gcv_below_1e4=sum(r["gcv_below_1e4"] for r in rows),
               gcv_median=float(np.median([r["lam_gcv"] for r in rows])),
               reim_median=float(np.median([r["lam_reim"] for r in rows])))
json.dump(dict(summary=summary, spectra=rows), open(ROOT / "results/lambda_selection.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
