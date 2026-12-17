"""Run the notebook's per-session analysis on every session of a dataset, headless, and
optionally the pooled cells afterwards.

Executes the code cells of Calcium_analysis_Suite2p.ipynb, read at run time so the batch
always matches the notebook: for each session, every code cell between the cellpose cell and
the '## Pooled Analysis' section -- the same as selecting the session in the first cell and
running those cells by hand. Figures are saved, not shown. Each session gets a new
timestamped <...>_Suite2p_Analysis folder (with this run's printed output in batch_log.txt);
older runs are left alone, and the pooled cells and R scripts use the latest run per session.
Segmentation is not part of the batch: every session must already have its cellpose
segmentation (cellpose cell, cellpose_resegment.py or make_matched_dataset.py).

Run in the notebook's environment (ca2analysis):
    python run_sessions_batch.py --dataset native|matched|core [--sessions name ...] [--pooled | --pooled-only]
"""
import argparse
import contextlib
import io
import json
import re
import sys
import time
import traceback
import warnings
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402

NB = Path(__file__).resolve().parent / 'Calcium_analysis_Suite2p.ipynb'
CELLPOSE_CELL = 'c3115e9a'


def run_cells(cell_list, ns, log):
    """Execute (id, source) cells in namespace ns, printing into log; return the failing id."""
    for cid, source in cell_list:
        with contextlib.redirect_stdout(log), warnings.catch_warnings():
            warnings.simplefilter('ignore')
            try:
                exec(compile(source, cid, 'exec'), ns)
            except Exception:
                log.write(traceback.format_exc())
                return cid
            finally:
                plt.close('all')
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--dataset', choices=['native', 'matched', 'core'], required=True)
    ap.add_argument('--sessions', nargs='*', default=None, help='session folder names (default: all)')
    ap.add_argument('--pooled', action='store_true', help='also run the pooled cells afterwards')
    ap.add_argument('--pooled-only', action='store_true', help='only run the pooled cells')
    a = ap.parse_args()
    sys.stdout.reconfigure(encoding='utf-8')

    cells = json.load(open(NB, encoding='utf-8'))['cells']
    ids = [c.get('id') for c in cells]
    i_cp = ids.index(CELLPOSE_CELL)
    i_pool = next(i for i, c in enumerate(cells) if c['cell_type'] == 'markdown'
                  and ''.join(c['source']).lstrip().startswith('## Pooled Analysis'))
    code = lambda rng: [(c['id'], ''.join(c['source'])) for c in rng if c['cell_type'] == 'code']
    session_cells, pooled_cells = code(cells[i_cp + 1:i_pool]), code(cells[i_pool + 1:])

    # the first cell with the requested dataset -> main_folder, pooled_folder, suite2p_paths
    setup = ''.join(cells[0]['source'])
    setup = re.sub(r"^DATASET = .*$", f"DATASET = {a.dataset!r}", setup, count=1, flags=re.M)
    setup = re.sub(r"^folder_path = suite2p_paths\[.*$", "folder_path = None", setup, count=1, flags=re.M)
    base = {'__name__': '__main__'}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(setup, 'setup', 'exec'), base)
    base['SHOW_FIGURES'] = False
    paths = [p for p in base['suite2p_paths'] if not a.sessions or p.parts[-4] in a.sessions]
    print(f"{a.dataset}: {base['main_folder']} ({len(paths)} session(s)) | pooled -> {base['pooled_folder']}",
          flush=True)

    failed = []
    if not a.pooled_only:
        for k, p in enumerate(paths, 1):
            ns, log, t0 = dict(base, folder_path=p), io.StringIO(), time.time()
            bad = run_cells(session_cells, ns, log)
            out_dir = ns.get('output_dir')
            if out_dir:
                Path(out_dir, 'batch_log.txt').write_text(log.getvalue(), encoding='utf-8')
            if bad:
                failed.append(p.parts[-4])
                print(f'[{k}/{len(paths)}] {p.parts[-4]}: FAILED in cell {bad}\n'
                      + log.getvalue()[-2500:], flush=True)
            else:
                print(f'[{k}/{len(paths)}] {p.parts[-4]}: {time.time() - t0:.0f} s, '
                      f'{len(ns["stat_cells"])} cells -> {Path(out_dir).name}', flush=True)

    if a.pooled or a.pooled_only:
        # the pooled cells use modules the per-session cells imported into the kernel
        import os
        import numpy as np
        import pandas as pd
        ns = dict(base, runPooled=True, np=np, pd=pd, plt=plt, os=os,
                  display=lambda obj: print(obj.data.to_string() if hasattr(obj, 'data') else obj))
        # the per-session cells' tunable constants (e.g. NEIGHBOUR_RADIUS_UM), used by pooled cells
        for _, source in session_cells:
            for line in source.splitlines():
                if re.match(r'^[A-Z][A-Z0-9_]*\s*=[^=].*# <<<<', line):
                    try:
                        exec(line, ns)
                    except Exception:
                        pass
        log = io.StringIO()
        bad = run_cells(pooled_cells, ns, log)
        print(log.getvalue()[-6000:] if bad else
              '\n'.join(l for l in log.getvalue().splitlines() if l.startswith(('Saved', '  [', 'Warning'))),
              flush=True)
        if bad:
            failed.append(f'pooled cell {bad}')
    if failed:
        sys.exit(f'FAILED: {failed}')


if __name__ == '__main__':
    main()
