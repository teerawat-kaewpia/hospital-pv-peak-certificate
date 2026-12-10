"""Compare a rerun with the reference outputs.

    python check_reproduction.py reference_outputs .                 every JSON file in reference_outputs and every CSV in
                                                                     reference_outputs/tables (rerun tables are in the run folder)
    python check_reproduction.py reference_outputs . results.json …  only the files named (JSON or CSV)
    options: --rtol 1e-6 --atol 1e-9 (numeric tolerance), --sha256 (also report byte identity)

JSON: the full structure is compared — keys, list lengths, value types and every leaf value: numbers within
|x - y| <= atol + rtol |x| (NaN equals NaN, infinities must match in sign), booleans, strings and null exactly.
CSV: column names, number of rows, numeric columns by the same rule (NaN equals NaN, infinities must match in sign, the
tolerance applies only between finite values), all other columns exactly.
A missing or unreadable file is a failure. The exit code is 0 only if every file passes."""
import argparse, glob, hashlib, json, math, os, sys
import numpy as np, pandas as pd

ap = argparse.ArgumentParser(); ap.add_argument('ref'); ap.add_argument('run'); ap.add_argument('files', nargs='*')
ap.add_argument('--rtol', type=float, default=1e-6); ap.add_argument('--atol', type=float, default=1e-9); ap.add_argument('--sha256', action='store_true')
a = ap.parse_args()
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()

def num_eq(x, y):
    x, y = float(x), float(y)
    if math.isnan(x) or math.isnan(y): return math.isnan(x) and math.isnan(y)
    if math.isinf(x) or math.isinf(y): return x == y
    return abs(x - y) <= a.atol + a.rtol*abs(x)

def cmp_json(x, y, path, out):
    """Append (path, reference, rerun) for every difference; return the number of leaves compared."""
    isnum = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
    if isinstance(x, dict) and isinstance(y, dict):
        n = 0
        for k in sorted(set(x) | set(y), key=str):
            if k not in y: out.append((f'{path}.{k}', 'present', 'missing')); continue
            if k not in x: out.append((f'{path}.{k}', 'missing', 'present')); continue
            n += cmp_json(x[k], y[k], f'{path}.{k}', out)
        return n
    if isinstance(x, list) and isinstance(y, list):
        if len(x) != len(y): out.append((path, f'list of {len(x)}', f'list of {len(y)}')); return 0
        return sum(cmp_json(u, v, f'{path}[{i}]', out) for i, (u, v) in enumerate(zip(x, y)))
    if isnum(x) and isnum(y):
        if not num_eq(x, y): out.append((path, x, y))
        return 1
    if type(x) is not type(y) or x != y: out.append((path, x, y))
    return 1

def load_json(p):   # JSON files may contain NaN / Infinity as written by Python
    with open(p, encoding='utf-8') as fh: return json.load(fh)

def cmp_csv(p, q, out):
    A = pd.read_csv(p, keep_default_na=True); B = pd.read_csv(q, keep_default_na=True)
    if list(A.columns) != list(B.columns): out.append(('columns', list(A.columns), list(B.columns))); return 0
    if len(A) != len(B): out.append(('rows', len(A), len(B))); return 0
    n = 0
    for c in A.columns:
        x, y = A[c], B[c]
        if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
            xv, yv = x.to_numpy(float), y.to_numpy(float)
            fin = np.isfinite(xv) & np.isfinite(yv)   # the tolerance applies only when both values are finite
            with np.errstate(invalid='ignore'):
                ok = ((np.isnan(xv) & np.isnan(yv)) | (np.isinf(xv) & np.isinf(yv) & (xv == yv))
                      | (fin & (np.abs(xv - yv) <= a.atol + a.rtol*np.abs(xv))))
        else:
            ok = (x.astype(str) == y.astype(str)).to_numpy()
        for i in np.where(~ok)[0][:5]: out.append((f'{c}[{i}]', x.iloc[i], y.iloc[i]))
        n += len(x)
    return n

if a.files:
    pairs = []
    for f in a.files:
        r = os.path.join(a.ref, f) if os.path.exists(os.path.join(a.ref, f)) or f.endswith('.json') else os.path.join(a.ref, 'tables', f)
        pairs.append((f, r, os.path.join(a.run, os.path.basename(f))))
else:
    pairs = [(os.path.basename(p), p, os.path.join(a.run, os.path.basename(p))) for p in sorted(glob.glob(os.path.join(a.ref, '*.json')))]
    pairs += [(os.path.basename(p), p, os.path.join(a.run, os.path.basename(p))) for p in sorted(glob.glob(os.path.join(a.ref, 'tables', '*.csv')))]
if not pairs: sys.exit('no reference files found')

failed = 0; identical = 0
for name, r, q in pairs:
    if not os.path.exists(r) or not os.path.exists(q):
        print(f'FAIL {name}: missing ({"reference" if not os.path.exists(r) else "rerun"})'); failed += 1; continue
    diffs = []
    try: n = cmp_json(load_json(r), load_json(q), '', diffs) if name.endswith('.json') else cmp_csv(r, q, diffs)
    except Exception as e: print(f'FAIL {name}: cannot read ({e})'); failed += 1; continue
    same = sha(r) == sha(q); identical += same
    tag = ' byte-identical' if (a.sha256 and same) else (' (bytes differ)' if a.sha256 else '')
    if diffs:
        failed += 1; print(f'FAIL {name}: {len(diffs)} differences in {n} values{tag}')
        for d in diffs[:5]: print('     ', d)
    else: print(f'ok   {name}: {n} values{tag}')
print(f'\n{len(pairs)} files, {len(pairs) - failed} passed, {failed} failed' + (f', {identical} byte-identical' if a.sha256 else '')
      + f' (rtol {a.rtol:g}, atol {a.atol:g})')
sys.exit(1 if failed else 0)
