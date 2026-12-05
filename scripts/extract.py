"""Extract spectra from the original lab xlsx files into tidy CSV (one file per spectrum).

The lab spreadsheets themselves are not part of this repository (data/raw/ holds the extracted spectra);
this script documents how data/raw/ was produced.  Usage:
    python scripts/extract.py <folder with the lab xlsx files> data/raw
"""
import sys, re, csv, openpyxl, pathlib
UP = pathlib.Path(sys.argv[1])
SRC = [('Local_02', 'Local_02.xlsx', 'Лист1', 1, 3),
       ('Local_03', 'Obobschenie_rezultatov_1_3.xlsx', 'Лист4', 0, 2),
       ('Local_04', 'Local_04.xlsx', 'Лист1', 1, 3),
       ('Local_05', 'Local_05.xlsx', 'Лист1', 1, 3)]
out = pathlib.Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
index = []
for sensor, fn, sh, hrow, drow in SRC:
    ws = openpyxl.load_workbook(UP/fn, data_only=True)[sh]
    rows = list(ws.iter_rows(values_only=True))
    for j, name in enumerate(rows[hrow]):
        if not isinstance(name, str): continue
        pts = []
        for r in rows[drow:]:
            if j+2 >= len(r): break
            f, zr, zi = r[j], r[j+1], r[j+2]
            if all(isinstance(v, (int, float)) for v in (f, zr, zi)) and f > 0:
                pts.append((f, zr, -zi))        # file stores -Z''; we keep Z'' with sign
        if len(pts) < 20: continue
        tag = re.sub(r'[^A-Za-z0-9_+]+', '_', name.replace('?', 'q')).strip('_')
        p = out/f'{sensor}__{tag}.csv'
        with open(p, 'w', newline='') as fh:
            w = csv.writer(fh); w.writerow(['freq_Hz', 'Zre_Ohm', 'Zim_Ohm']); w.writerows(pts)
        index.append((sensor, name, p.name, len(pts), min(x[0] for x in pts)))
for i in index: print(i)
