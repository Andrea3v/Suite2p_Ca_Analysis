"""Build a resolution-matched copy of a dataset: every session's registered movie downsampled
to ONE common pixel size, then re-segmented with cellpose and re-extracted.

Why: ROI size, dF/F amplitude, burst frequency/FWHM and coupling all depend on the pixel size,
and in Data_new2 the pixel size goes up with age (14-15 w sessions 0.7-1.0 um/px, 17-19 w
1.35-2.9 um/px). Comparing ages at one pixel size removes that difference. Images can't be
upsampled, so the target is the coarsest session's pixel size (default: the largest found).

For each session of SRC (default X:\\Boaz_CA\\Data_new2) that has a cellpose segmentation:
  1. plane0/data.bin is downsampled frame by frame by area averaging (cv2.INTER_AREA) to the
     target pixel size, and ops.npy is adjusted (image size, mean/reference images, valid
     range). SRC is only read.
  2. the effective pixel size goes to DST/<session>/pixel_size_um.txt: the copy has no .nd2,
     and the notebook reads this file instead.
  3. cellpose_resegment.py re-segments the copy with the same settings as the session's
     native segmentation (read from its cellpose_resegmentation.txt; diameters stay in um).
A session whose copy is already segmented is skipped unless --force is given.
Afterwards run the per-session analysis on DST (the notebook with DATASET = 'matched', or
run_sessions_batch.py --dataset matched).

Run in the suite2p_0146 environment (cv2, Suite2p, cellpose):
    X:\\conda\\envs\\suite2p_0146\\python.exe make_matched_dataset.py
        [--src X:\\Boaz_CA\\Data_new2] [--dst X:\\Boaz_CA\\Data_matched]
        [--target-um-per-px 2.869] [--sessions name ...] [--force]
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import cv2
import numpy as np

MARKER = 'cellpose_resegmentation.txt'
PX_FILE = 'pixel_size_um.txt'
PLANE0 = Path('output', 'suite2p', 'plane0')
HERE = Path(__file__).resolve().parent


def native_info(plane0):
    """Pixel size and cellpose settings of a session's native segmentation (from its marker)."""
    text = (plane0 / MARKER).read_text(encoding='utf-8')
    m = re.search(r'Pixel size: ([0-9.]+) um/px', text)
    p = [line for line in text.splitlines() if line.startswith('params: ')]
    if not m or not p:
        raise ValueError(f'{plane0 / MARKER} has no pixel size or no params line')
    return float(m.group(1)), json.loads(p[0][len('params: '):])


def downsample(src, dst, um, target):
    """Write the downsampled data.bin + ops.npy to dst; return the effective (x, y) um/px."""
    ops = np.load(src / 'ops.npy', allow_pickle=True).item()
    T, Ly, Lx = ops['nframes'], ops['Ly'], ops['Lx']
    Ly2, Lx2 = int(round(Ly * um / target)), int(round(Lx * um / target))
    dst.mkdir(parents=True, exist_ok=True)
    if (Ly2, Lx2) == (Ly, Lx):        # already at the target pixel size
        shutil.copyfile(src / 'data.bin', dst / 'data.bin')
        np.save(dst / 'ops.npy', ops)
        return um, um
    mov = np.memmap(src / 'data.bin', dtype=np.int16, mode='r', shape=(T, Ly, Lx))
    out = np.memmap(dst / 'data.bin', dtype=np.int16, mode='w+', shape=(T, Ly2, Lx2))

    def resize(img):
        return cv2.resize(np.asarray(img, np.float32), (Lx2, Ly2), interpolation=cv2.INTER_AREA)

    for t in range(T):
        out[t] = np.clip(np.round(resize(mov[t])), -32768, 32767).astype(np.int16)
    out.flush()
    del out
    sy, sx = Ly / Ly2, Lx / Lx2       # source pixels per new pixel
    for key in ('meanImg', 'refImg', 'meanImgE'):
        if isinstance(ops.get(key), np.ndarray) and ops[key].shape == (Ly, Lx):
            ops[key] = resize(ops[key])
    (y0, y1), (x0, x1) = ops['yrange'], ops['xrange']
    ops['yrange'] = [int(np.ceil(y0 / sy)), min(int(np.floor(y1 / sy)), Ly2)]
    ops['xrange'] = [int(np.ceil(x0 / sx)), min(int(np.floor(x1 / sx)), Lx2)]
    ops.update(Ly=Ly2, Lx=Lx2)
    for key in ('max_proj', 'Vcorr'):  # recomputed by the detection step
        ops.pop(key, None)
    np.save(dst / 'ops.npy', ops)
    return um * sx, um * sy


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--src', default=r'X:\Boaz_CA\Data_new2')
    ap.add_argument('--dst', default=r'X:\Boaz_CA\Data_matched')
    ap.add_argument('--target-um-per-px', type=float, default=None,
                    help='default: the largest pixel size among the sessions')
    ap.add_argument('--sessions', nargs='*', default=None, help='session folder names (default: all)')
    ap.add_argument('--force', action='store_true', help='rebuild sessions that are already done')
    a = ap.parse_args()

    src_root, dst_root = Path(a.src), Path(a.dst)
    # <src>/<session>/output/suite2p/plane0/<MARKER>: the session folder is 4 levels up
    sessions = sorted(p.parents[3].name for p in src_root.glob(str(Path('*', PLANE0, MARKER))))
    if a.sessions:
        sessions = [s for s in sessions if s in a.sessions]
    info = {s: native_info(src_root / s / PLANE0) for s in sessions}
    target = a.target_um_per_px or max(um for um, _ in info.values())
    print(f'{len(sessions)} session(s) from {src_root} -> {dst_root}, target {target:.3f} um/px', flush=True)
    dst_root.mkdir(parents=True, exist_ok=True)
    (dst_root / 'README.txt').write_text(
        f'Resolution-matched copy of {src_root}, built by {Path(__file__).name}.\n'
        f'Every session downsampled (area averaging) to {target:.3f} um/px, then re-segmented with\n'
        f'cellpose using the settings of its native segmentation. Each session folder holds\n'
        f'{PX_FILE} (effective pixel size) instead of the .nd2. Analyse with DATASET = "matched"\n'
        f'in the notebook and dataset <- "matched" in the R scripts.\n', encoding='utf-8')

    for s in sessions:
        src, dst = src_root / s / PLANE0, dst_root / s / PLANE0
        um, params = info[s]
        if (dst / MARKER).exists() and not a.force:
            print(f'{s}: already built; skipping (--force to rebuild)', flush=True)
            continue
        ux, uy = downsample(src, dst, um, target)
        (dst_root / s / PX_FILE).write_text(
            f'{ux:.6f}\n'
            f'# effective pixel size (um/px) of this resolution-matched copy, x direction '
            f'(y: {uy:.6f})\n'
            f'# source: {src_root / s} at {um:.4f} um/px, downsampled {target / um:.2f}x by area '
            f'averaging ({Path(__file__).name}, {datetime.now():%Y-%m-%d %H:%M})\n', encoding='utf-8')
        print(f'{s}: {um:.3f} -> {ux:.3f} um/px', flush=True)
        cmd = [sys.executable, '-W', 'ignore', str(HERE / 'cellpose_resegment.py'), str(dst),
               '--um-per-px', str(ux), '--image', params['image'],
               '--diameter-um', str(params['diameter_um']), '--flow', str(params['flow_threshold']),
               '--cellprob', str(params['cellprob_threshold']), '--force'] \
            + (['--shrink'] if params.get('mask_shrink') else [])
        r = subprocess.run(cmd, capture_output=True, text=True, encoding='utf-8', errors='replace',
                           env=dict(os.environ, PYTHONIOENCODING='utf-8'))
        for line in r.stdout.splitlines():
            if line.startswith('####'):
                print('  ' + line, flush=True)
        if r.returncode != 0:
            print(r.stdout[-3000:] + r.stderr[-3000:], flush=True)
            sys.exit(f'{s}: cellpose re-segmentation failed (exit {r.returncode})')


if __name__ == '__main__':
    main()
