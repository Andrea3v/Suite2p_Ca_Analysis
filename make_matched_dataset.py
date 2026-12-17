"""Build a resolution-matched copy of a dataset: every session's registered movie downsampled
to ONE common pixel size, and F, Fneu and spks re-extracted from it.

Why: ROI size, dF/F amplitude, burst frequency/FWHM and coupling all depend on the pixel size,
and in Data_new2 the pixel size goes up with age (14-15 w sessions 0.7-1.0 um/px, 17-19 w
1.35-2.9 um/px). Comparing ages at one pixel size removes that difference. Images can't be
upsampled, so the target is the coarsest session's pixel size (default: the largest found).

For each session of SRC (default X:\\Boaz_CA\\Data_new2) that has a cellpose segmentation:
  1. plane0/data.bin is downsampled frame by frame by area averaging (cv2.INTER_AREA) to the
     target pixel size, and ops.npy is adjusted (image size, mean/reference images, valid
     range). SRC is only read. A downsampled movie already in DST from an earlier build at the
     same pixel size is reused (--redownsample to write it again).
  2. the effective pixel size goes to DST/<session>/pixel_size_um.txt: the copy has no .nd2,
     and the notebook reads this file instead.
  3. ROIs (--rois):
       native   [default] the session keeps the ROIs of its native segmentation. Every mask is
                projected onto the downsampled pixel grid: a coarse pixel belongs to the ROI
                that covers most of it, if that ROI covers at least half of it (a ROI too small
                for that keeps the one coarse pixel it covers most). F, Fneu and spks are then
                extracted from the downsampled movie by Suite2p, with the ROI weights Suite2p
                gives a cellpose mask. Same cells, same numbering and the same iscell.npy as
                the native session: only the pixels change. Each ROI covers as many pixels per
                um^2 as in the coarsest session, and its edge pixels take in the surrounding
                light the way they do there.
       cellpose re-segment the downsampled movie with cellpose (cellpose_resegment.py) using
                the session's native settings (from its cellpose_resegmentation.txt). At the
                target pixel size the young sessions' neighbouring cells merge into blobs, so
                these ROIs are often not the same cells as in the native segmentation.
  4. --core-um2 A (with --rois native; default 0 = whole ROIs): every ROI's trace F comes from
     a fixed-area core, at most round(A / pixel area) pixels -- the same number in every
     session, since all are at one pixel size. The core is the ROI's pixels nearest its
     brightness peak (the brightest point of the native mean image inside the native ROI,
     smoothed over CORE_SMOOTH_UM), so in a ROI that took in two cells it sits on one of them.
     ROIs smaller than the core keep all their pixels. Neuropil masks still come from the
     whole ROIs (a ROI's trimmed rim is not neuropil for its neighbours); stat.npy keeps the
     whole ROI in ypix_full / xpix_full / lam_full.
     Why: physical ROI size goes up with the native pixel size (low-zoom images are blurrier,
     cellpose draws bigger masks and sometimes takes in neighbours): at 2.87 um/px the 14-15 w
     sessions' ROIs have ~10-20 pixels, the 2.4-2.9 um/px sessions' 31-58. A larger ROI adds
     more light that doesn't respond, which lowers dF/F.
A session already built in DST is skipped unless --force is given. After changing a native
session's segmentation, rebuild it: --sessions <name> --force.
Afterwards run the per-session analysis on DST (the notebook with DATASET = 'matched' or
'core', or run_sessions_batch.py --dataset matched|core).

Run in the suite2p_0146 environment (cv2, Suite2p, cellpose):
    X:\\conda\\envs\\suite2p_0146\\python.exe make_matched_dataset.py
        [--src X:\\Boaz_CA\\Data_new2] [--dst X:\\Boaz_CA\\Data_matched]
        [--target-um-per-px 2.869] [--rois native|cellpose] [--core-um2 60]
        [--sessions name ...] [--force] [--redownsample]
The fixed-area-core dataset (DATASET = 'core'):
    ... make_matched_dataset.py --dst X:\\Boaz_CA\\Data_matched_core --core-um2 60
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import warnings
from datetime import datetime
from pathlib import Path

import cv2
import numpy as np

MARKER = 'cellpose_resegmentation.txt'
PROJECTED = 'ROIs: native ROIs projected'   # marker line of a --rois native build
PX_FILE = 'pixel_size_um.txt'
PLANE0 = Path('output', 'suite2p', 'plane0')
CORE_SMOOTH_UM = 3.0   # smoothing (Gaussian sigma) of the mean image to find a ROI's brightness peak
HERE = Path(__file__).resolve().parent


def native_info(plane0):
    """Pixel size and cellpose settings of a session's native segmentation (from its marker)."""
    text = (plane0 / MARKER).read_text(encoding='utf-8')
    m = re.search(r'Pixel size: ([0-9.]+) um/px', text)
    p = [line for line in text.splitlines() if line.startswith('params: ')]
    if not m or not p:
        raise ValueError(f'{plane0 / MARKER} has no pixel size or no params line')
    return float(m.group(1)), json.loads(p[0][len('params: '):])


def resize(img, Ly2, Lx2):
    return cv2.resize(np.asarray(img, np.float32), (Lx2, Ly2), interpolation=cv2.INTER_AREA)


def downsample(src, dst, um, target, reuse):
    """Write the downsampled data.bin + ops.npy to dst. Returns (ops, effective x and y um/px,
    whether an existing data.bin was reused)."""
    ops = np.load(src / 'ops.npy', allow_pickle=True).item()
    T, Ly, Lx = ops['nframes'], ops['Ly'], ops['Lx']
    Ly2, Lx2 = int(round(Ly * um / target)), int(round(Lx * um / target))
    sy, sx = Ly / Ly2, Lx / Lx2       # source pixels per new pixel
    dst.mkdir(parents=True, exist_ok=True)
    if (Ly2, Lx2) != (Ly, Lx):
        for key in ('meanImg', 'refImg', 'meanImgE'):
            if isinstance(ops.get(key), np.ndarray) and ops[key].shape == (Ly, Lx):
                ops[key] = resize(ops[key], Ly2, Lx2)
        (y0, y1), (x0, x1) = ops['yrange'], ops['xrange']
        ops['yrange'] = [int(np.ceil(y0 / sy)), min(int(np.floor(y1 / sy)), Ly2)]
        ops['xrange'] = [int(np.ceil(x0 / sx)), min(int(np.floor(x1 / sx)), Lx2)]
        if ops.get('diameter'):
            ops['diameter'] = float(np.mean(ops['diameter'])) / np.sqrt(sy * sx)
        ops.update(Ly=Ly2, Lx=Lx2)
        for key in ('max_proj', 'Vcorr'):  # recomputed by cellpose detection; unused otherwise
            ops.pop(key, None)
    np.save(dst / 'ops.npy', ops)

    out_file = dst / 'data.bin'
    if reuse and out_file.exists() and out_file.stat().st_size == T * Ly2 * Lx2 * 2:
        return ops, um * sx, um * sy, True
    if (Ly2, Lx2) == (Ly, Lx):        # already at the target pixel size
        shutil.copyfile(src / 'data.bin', out_file)
        return ops, um, um, False
    mov = np.memmap(src / 'data.bin', dtype=np.int16, mode='r', shape=(T, Ly, Lx))
    out = np.memmap(out_file, dtype=np.int16, mode='w+', shape=(T, Ly2, Lx2))
    for t in range(T):
        out[t] = np.clip(np.round(resize(mov[t], Ly2, Lx2)), -32768, 32767).astype(np.int16)
    out.flush()
    del out
    return ops, um * sx, um * sy, False


def area_cover(n, n2):
    """Native index i (of n) -> the two coarse indices (of n2) it falls in and the fraction of
    each coarse pixel's width it covers: the geometry of cv2.INTER_AREA."""
    s = n / n2
    lo, hi = np.arange(n) / s, np.arange(1, n + 1) / s
    j0 = np.minimum(np.floor(lo).astype(int), n2 - 1)
    w0 = np.minimum(hi, j0 + 1) - lo
    return j0, w0, np.minimum(j0 + 1, n2 - 1), np.clip(hi - lo - w0, 0, None)


def project_rois(stat, Ly, Lx, ops2, image):
    """Native ROIs (stat at Ly x Lx) -> ROI masks on the downsampled grid of ops2.
    Returns (stat list with ypix/xpix/lam, number of ROIs that kept only their best pixel)."""
    Ly2, Lx2 = ops2['Ly'], ops2['Lx']
    (jy0, wy0, jy1, wy1), (jx0, wx0, jx1, wx1) = area_cover(Ly, Ly2), area_cover(Lx, Lx2)
    roi, pix, cov, lamw = [], [], [], []
    for r, s in enumerate(stat):
        y, x, lam = s['ypix'], s['xpix'], s['lam']
        lin = np.concatenate([jy0[y] * Lx2 + jx0[x], jy0[y] * Lx2 + jx1[x],
                              jy1[y] * Lx2 + jx0[x], jy1[y] * Lx2 + jx1[x]])
        w = np.concatenate([wy0[y] * wx0[x], wy0[y] * wx1[x], wy1[y] * wx0[x], wy1[y] * wx1[x]])
        u, inv = np.unique(lin, return_inverse=True)
        c = np.bincount(inv, weights=w)          # fraction of each coarse pixel this ROI covers
        roi.append(np.full(len(u), r))
        pix.append(u)
        cov.append(c)
        lamw.append(np.bincount(inv, weights=w * np.tile(lam, 4)) / np.maximum(c, 1e-12))
    roi, pix, cov, lamw = map(np.concatenate, (roi, pix, cov, lamw))

    # a coarse pixel goes to the ROI that covers most of it, if that ROI covers at least half
    order = np.lexsort((-cov, pix))
    best = np.zeros(len(pix), bool)
    best[order[np.r_[True, pix[order][1:] != pix[order][:-1]]]] = True
    own = best & (cov >= 0.5 - 1e-9)

    # ROI weights as Suite2p's cellpose mode sets them (image 'mean'/'enhanced': from the mean
    # image); for 'max'/'ratio' (max projection, not kept) the native weights, area-averaged
    if image in ('mean', 'enhanced'):
        mi = ops2['meanImg']
        (y0, y1), (x0, x1) = ops2['yrange'], ops2['xrange']
        p1, p99 = np.percentile(mi[y0:y1, x0:x1], [1, 99])
        wmap = (0.1 + np.clip((mi - p1) / (p99 - p1), 0, 1)).ravel()
    else:
        wmap = None

    out, n_single = [], 0
    for r in range(len(stat)):
        sel = np.flatnonzero((roi == r) & own)
        if len(sel) == 0:                         # too small: keep its best-covered pixel
            mine = np.flatnonzero(roi == r)
            sel = mine[[np.argmax(cov[mine])]]
            n_single += 1
        p = pix[sel]
        out.append({'ypix': (p // Lx2).astype(int), 'xpix': (p % Lx2).astype(int),
                    'lam': (wmap[p] if wmap is not None else lamw[sel]).astype(np.float32)})
    return out, n_single


def core_rois(rois, stat, ops, ops2, um, n_core):
    """Trim every projected ROI (rois, on the grid of ops2) to its n_core pixels nearest the
    brightness peak of the native ROI (stat, ops: native; um: native um/px). The whole ROI is
    kept in ypix_full / xpix_full / lam_full. Returns the number of ROIs trimmed."""
    from scipy.ndimage import gaussian_filter
    img = gaussian_filter(np.asarray(ops['meanImg'], np.float64), CORE_SMOOTH_UM / um)
    sy, sx = ops['Ly'] / ops2['Ly'], ops['Lx'] / ops2['Lx']
    n_cut = 0
    for r, s in zip(rois, stat):
        r['ypix_full'], r['xpix_full'], r['lam_full'] = r['ypix'], r['xpix'], r['lam']
        if len(r['ypix']) <= n_core:
            continue
        k = np.argmax(img[s['ypix'], s['xpix']])
        py, px = (s['ypix'][k] + 0.5) / sy, (s['xpix'][k] + 0.5) / sx   # peak, in coarse pixels
        keep = np.argsort(np.hypot(r['ypix'] + 0.5 - py, r['xpix'] + 0.5 - px), kind='stable')[:n_core]
        r['ypix'], r['xpix'], r['lam'] = r['ypix'][keep], r['xpix'][keep], r['lam'][keep]
        n_cut += 1
    return n_cut


def _neuropil_from_full_rois(masks):
    """Suite2p's create_masks, with the cell masks from ypix/xpix (the cores) but the neuropil
    masks built around, and excluding, the whole ROIs (ypix_full/xpix_full)."""
    def create_masks(stats, Ly, Lx, ops):
        full = [{'ypix': s['ypix_full'], 'xpix': s['xpix_full'], 'lam': s['lam_full'],
                 'radius': s['radius_full'], 'overlap': np.zeros(len(s['ypix_full']), bool)}
                for s in stats]
        _, neuropil = masks.create_masks(full, Ly, Lx, ops)
        cells = [masks.create_cell_mask(s, Ly=Ly, Lx=Lx, allow_overlap=ops['allow_overlap'])
                 for s in stats]
        return cells, neuropil
    return create_masks


def extract_native_rois(src, dst, ops2, image, um, n_core=0):
    """Project the native ROIs of src onto the downsampled movie in dst (trimmed to n_core-pixel
    cores if n_core > 0) and extract F, Fneu and spks there with Suite2p. Writes
    stat/F/Fneu/spks/iscell(_classifier)/ops to dst."""
    warnings.filterwarnings('ignore')
    os.environ['MPLBACKEND'] = 'Agg'   # Suite2p imports matplotlib; no figures are drawn
    import suite2p
    from suite2p.detection.stats import roi_stats
    from suite2p.extraction import extract, masks

    stat = np.load(src / 'stat.npy', allow_pickle=True)
    ops = np.load(src / 'ops.npy', allow_pickle=True).item()
    stat2, n_single = project_rois(stat, ops['Ly'], ops['Lx'], ops2, image)
    a_full = np.median([len(s['ypix']) for s in stat2])

    def stats(rois):   # max_overlap=None: no ROI dropped
        return roi_stats(np.array(rois), ops2['Ly'], ops2['Lx'], aspect=ops2.get('aspect'),
                         diameter=ops2.get('diameter'), max_overlap=None,
                         do_crop=ops2.get('soma_crop', 1))
    n_cut = 0
    if n_core:
        for r, f in zip(stat2, stats([dict(r) for r in stat2])):
            r['radius_full'] = f['radius']   # the neuropil masks need the whole ROI's radius
        n_cut = core_rois(stat2, stat, ops, ops2, um, n_core)
    stat2 = stats(stat2)
    n_shared = int(sum(s['overlap'].sum() for s in stat2))

    tmp = tempfile.mkdtemp(prefix='matched_rois_')
    create_masks0 = extract.create_masks
    if n_core:
        extract.create_masks = _neuropil_from_full_rois(masks)
    try:
        run = dict(ops2, reg_file=str(dst / 'data.bin'), do_registration=0, roidetect=True,
                   spikedetect=True, do_regmetrics=False, use_builtin_classifier=True,
                   classifier_path='', delete_bin=False, move_bin=False, save_mat=False,
                   save_NWB=False, fast_disk=tmp, save_path0=tmp, save_folder='suite2p')
        for k in ('raw_file', 'reg_file_chan2', 'raw_file_chan2'):
            run.pop(k, None)
        ops_tmp = os.path.join(tmp, 'ops.npy')
        np.save(ops_tmp, run)
        with open(os.devnull, 'w') as quiet, _redirect(quiet):
            suite2p.run_plane(run, ops_path=ops_tmp, stat=stat2)
        for f in ('stat.npy', 'F.npy', 'Fneu.npy', 'spks.npy'):
            shutil.copyfile(os.path.join(tmp, f), dst / f)
        run = np.load(ops_tmp, allow_pickle=True).item()
    finally:
        extract.create_masks = create_masks0
        shutil.rmtree(tmp, ignore_errors=True)
    # the native session's cell labels (and any GUI curation), ROI for ROI
    shutil.copyfile(src / 'iscell.npy', dst / 'iscell.npy')
    if (src / 'iscell_classifier.npy').exists():
        shutil.copyfile(src / 'iscell_classifier.npy', dst / 'iscell_classifier.npy')
    run.update(reg_file=str(dst / 'data.bin'), save_path=str(dst), ops_path=str(dst / 'ops.npy'),
               fast_disk=str(dst), save_path0=str(dst.parents[1]), save_folder='suite2p')
    np.save(dst / 'ops.npy', run)

    a_nat = np.median([len(s['ypix']) for s in stat])
    a_core = np.median([len(s['ypix']) for s in stat2])
    return len(stat2), a_nat, a_full, a_core, n_single, n_shared, n_cut


class _redirect:
    """Send stdout to a file (Suite2p prints a lot)."""
    def __init__(self, fh):
        self.fh = fh

    def __enter__(self):
        self.old, sys.stdout = sys.stdout, self.fh

    def __exit__(self, *exc):
        sys.stdout = self.old


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--src', default=r'X:\Boaz_CA\Data_new2')
    ap.add_argument('--dst', default=r'X:\Boaz_CA\Data_matched')
    ap.add_argument('--target-um-per-px', type=float, default=None,
                    help='default: the largest pixel size among the sessions')
    ap.add_argument('--rois', choices=['native', 'cellpose'], default='native',
                    help='native = project the native ROIs (default); cellpose = re-segment')
    ap.add_argument('--core-um2', type=float, default=0.0,
                    help='traces from a fixed-area core of every ROI, in um^2 (0 = whole ROIs)')
    ap.add_argument('--sessions', nargs='*', default=None, help='session folder names (default: all)')
    ap.add_argument('--force', action='store_true', help='rebuild sessions that are already done')
    ap.add_argument('--redownsample', action='store_true',
                    help='write the downsampled movie again even if DST already has it')
    a = ap.parse_args()
    if a.core_um2 and a.rois != 'native':
        ap.error('--core-um2 needs --rois native')

    src_root, dst_root = Path(a.src), Path(a.dst)
    # <src>/<session>/output/suite2p/plane0/<MARKER>: the session folder is 4 levels up
    all_sessions = sorted(p.parents[3].name for p in src_root.glob(str(Path('*', PLANE0, MARKER))))
    info = {s: native_info(src_root / s / PLANE0) for s in all_sessions}
    # the target comes from ALL sessions, so a partial rebuild keeps the same pixel size
    target = a.target_um_per_px or max(um for um, _ in info.values())
    sessions = [s for s in all_sessions if not a.sessions or s in a.sessions]
    core_txt = f', traces from a fixed {a.core_um2:g} um2 core per ROI' if a.core_um2 else ''
    print(f'{len(sessions)} session(s) from {src_root} -> {dst_root}, target {target:.3f} um/px, '
          f'ROIs: {a.rois}{core_txt}', flush=True)
    dst_root.mkdir(parents=True, exist_ok=True)
    name = 'core' if a.core_um2 else 'matched'
    (dst_root / 'README.txt').write_text(
        f'Resolution-matched copy of {src_root}, built by {Path(__file__).name}.\n'
        f'Every session downsampled (area averaging) to {target:.3f} um/px. ' +
        ('ROIs: each session keeps its native ROIs,\nprojected onto the downsampled pixel grid '
         '(no re-segmentation); F, Fneu and spks re-extracted\nfrom the downsampled movie. '
         if a.rois == 'native' else
         'ROIs: re-segmented with cellpose\nusing the settings of the native segmentation. ') +
        (f'Each ROI\'s trace F comes from its {a.core_um2:g} um2 core: the\n'
         f'pixels nearest its brightness peak, the same number in every session; neuropil from\n'
         f'the whole ROIs (kept in stat.npy as ypix_full / xpix_full). ' if a.core_um2 else '') +
        f'Each session folder holds {PX_FILE}\n(effective pixel size) instead of the .nd2. Analyse '
        f'with DATASET = "{name}" in the notebook\nand dataset <- "{name}" in the R scripts.\n',
        encoding='utf-8')

    for s in sessions:
        src, dst = src_root / s / PLANE0, dst_root / s / PLANE0
        um, params = info[s]
        if (dst / MARKER).exists() and not a.force:
            print(f'{s}: already built; skipping (--force to rebuild)', flush=True)
            continue
        ops2, ux, uy, reused = downsample(src, dst, um, target, reuse=not a.redownsample)
        (dst_root / s / PX_FILE).write_text(
            f'{ux:.6f}\n'
            f'# effective pixel size (um/px) of this resolution-matched copy, x direction '
            f'(y: {uy:.6f})\n'
            f'# source: {src_root / s} at {um:.4f} um/px, downsampled {target / um:.2f}x by area '
            f'averaging ({Path(__file__).name}, {datetime.now():%Y-%m-%d %H:%M})\n', encoding='utf-8')
        print(f'{s}: {um:.3f} -> {ux:.3f} um/px' + (' (downsampled movie reused)' if reused else ''),
              flush=True)

        if a.rois == 'cellpose':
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
            continue

        n_core = max(1, int(round(a.core_um2 / (ux * uy)))) if a.core_um2 else 0
        n, a_nat, a_full, a_core, n_single, n_shared, n_cut = extract_native_rois(
            src, dst, ops2, params['image'], um, n_core)
        summary = (f'{n} ROIs, median {a_nat:.0f} px at {um:.3f} um/px = {a_nat * um * um:.0f} um2 '
                   f'-> {a_full:.0f} px at {ux:.3f} um/px = {a_full * ux * uy:.0f} um2 | '
                   f'{n_single} ROI(s) smaller than half a pixel kept their best pixel | '
                   f'{n_shared} pixel(s) shared by 2 ROIs (left out of both traces)')
        if n_core:
            summary += (f' | core {n_core} px = {n_core * ux * uy:.0f} um2: {n_cut} ROIs trimmed, '
                        f'{n - n_cut} smaller kept whole (median {a_core:.0f} px per trace)')
        (dst / MARKER).write_text(
            f'Resolution-matched copy, {datetime.now():%Y-%m-%d %H:%M}, by {Path(__file__).name}\n'
            f'Session: {s}\n'
            f'params: {json.dumps(params)}\n'
            f'{PROJECTED} from {src} (no re-segmentation): a coarse pixel belongs to\n'
            f'  the ROI covering most of it if that covers >= half of it; same ROI order and iscell.npy\n' +
            (f'Core: F from at most {n_core} px ({a.core_um2:g} um2) per ROI, nearest its brightness '
             f'peak (native mean image,\n  smoothed {CORE_SMOOTH_UM:g} um); neuropil from the whole ROIs '
             f'(stat.npy: ypix_full / xpix_full / lam_full)\n' if n_core else '') +
            f'Pixel size: {ux:.3f} um/px (native {um:.3f} um/px, downsampled {target / um:.2f}x)\n'
            f'Result: {summary}\n'
            f'To change the ROIs, re-segment the native session, then rebuild this copy with\n'
            f'make_matched_dataset.py --dst {dst_root} ' +
            (f'--core-um2 {a.core_um2:g} ' if n_core else '') +
            f'--sessions {s} --force\n', encoding='utf-8')
        print(f'  #### {summary}', flush=True)


if __name__ == '__main__':
    main()
