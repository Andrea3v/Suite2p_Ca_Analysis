"""Repair spks.npy for ROIs merged in the Suite2p GUI.

The Suite2p 0.14.6 GUI merge runs OASIS on the raw trace without Suite2p's baseline step,
so merged ROIs get NaN or wrongly scaled spks. This recomputes spks for every merged ROI
(stat[i]['imerge'] non-empty) with the pipeline's own preprocess + OASIS and the session's ops.
Other ROIs are not touched. Safe to rerun: the result is the same each time.

Before changing a session it saves the current file as spks_backup_<YYYYMMDD_HHMM>.npy
in the same plane0 folder.

Run in the suite2p_0146 environment, after merging in the GUI (close the GUI first):
    conda activate X:\\conda\\envs\\suite2p_0146
    python X:\\Boaz_CA\\Suite2p_Ca_Analysis\\fix_merged_spks.py X:\\Boaz_CA\\Data_cellpose
The argument can be a data folder (all sessions inside) or a single session folder.
"""
import sys, shutil
from datetime import datetime
from pathlib import Path
import numpy as np
from suite2p.extraction import preprocess, oasis

if len(sys.argv) != 2:
    sys.exit(__doc__)
root = Path(sys.argv[1])
planes = sorted(p.parent for p in root.rglob('stat.npy') if p.parent.name.startswith('plane'))
if not planes:
    sys.exit(f'No Suite2p plane folders (with stat.npy) found under {root}')
stamp = datetime.now().strftime('%Y%m%d_%H%M')

for d in planes:
    name = d.parents[2].name if len(d.parents) > 2 else str(d)   # <session>/output/suite2p/plane0
    st = np.load(d / 'stat.npy', allow_pickle=True)
    merged = np.array([i for i, s in enumerate(st) if len(s.get('imerge', [])) > 0], int)
    if not len(merged):
        print(f'{name:28s} no merged ROIs, untouched')
        continue
    ops = np.load(d / 'ops.npy', allow_pickle=True).item()
    F, Fn, sp = np.load(d / 'F.npy'), np.load(d / 'Fneu.npy'), np.load(d / 'spks.npy')
    assert sp.shape == F.shape and len(st) == len(F), f'{name}: stat/F/spks sizes do not match'
    dF = preprocess(F=F[merged] - ops['neucoeff'] * Fn[merged], baseline=ops['baseline'],
                    win_baseline=ops['win_baseline'], sig_baseline=ops['sig_baseline'],
                    fs=ops['fs'], prctile_baseline=ops['prctile_baseline'])
    new = oasis(F=dF, batch_size=ops['batch_size'], tau=ops['tau'], fs=ops['fs'])
    assert np.isfinite(new).all(), f'{name}: recomputed spks contain NaN'
    nan_before = int((~np.isfinite(sp[merged]).all(1)).sum())
    shutil.copy2(d / 'spks.npy', d / f'spks_backup_{stamp}.npy')
    sp = sp.copy(); sp[merged] = new.astype(sp.dtype)
    np.save(d / 'spks.npy', sp)
    print(f'{name:28s} recomputed {len(merged):2d} merged ROIs ({nan_before} were NaN); '
          f'backup: spks_backup_{stamp}.npy')
