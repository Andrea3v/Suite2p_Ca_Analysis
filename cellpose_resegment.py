"""Cellpose re-segmentation of one Suite2p session, IN PLACE.

Replaces Suite2p's default ROI detection with cellpose (Suite2p's anatomical mode) run on the
session's registered movie (plane0/data.bin), and re-extracts F, Fneu and spks from the new
ROIs. stat.npy, F.npy, Fneu.npy, spks.npy, iscell.npy, ops.npy (and Fall.mat, if present) in
plane0 are overwritten: the previous segmentation is NOT kept. data.bin is only read (MD5
checked before/after), so a segmentation can always be redone from it.

Parameters (command line; the notebook's "Cellpose re-segmentation" cell sets them):
  --image       image cellpose segments (Suite2p's anatomical_only):
                  mean     = mean image (2)                           [default]
                  max      = max projection of the high-pass filtered movie (4)
                  enhanced = Suite2p's enhanced mean image, meanImgE (3)
                  ratio    = log(max projection / mean), highlights active cells (1)
  --diameter-um typical cell diameter in um; converted to px with --um-per-px. Cellpose
                rescales the image so cells are ~30 px across (scale = 30 / diameter_px).
                0 = no rescaling (cellpose's default)                [default 0]
  --flow        flow_threshold: higher keeps more, less regular masks [default 1.5]
  --cellprob    cellprob_threshold: lower = bigger masks, more dim cells [default -3]
  --um-per-px   pixel size from the recording .nd2 (the notebook reads it). Needed for
                --diameter-um and --shrink.
  --shrink      trim 1 px off every mask boundary, only when um/px <= 1.2 (high zoom), so
                that neighbours don't share edge pixels; a ROI keeps its full mask if fewer
                than 15 px would remain. Off by default: trimmed masks are purer cell cores
                (dF/F ~7-10% higher), and low-zoom sessions can't get the same trim, so it
                makes sessions recorded at different zoom less comparable.
  --force       redo even if this session was already re-segmented.
Defaults = the settings of X:\\Boaz_CA\\Data_cellpose (Nov 2026), except the mask shrink,
which Data_cellpose had at <= 1.2 um/px and is off by default since 2026-11-27.
iscell.npy: every ROI = cell (column 1 keeps the classifier probability); the built-in
classifier's own labels are saved as iscell_classifier.npy. Cellpose drops masks < 15 px.

Runs ONCE per session: the last step writes plane0/cellpose_resegmentation.txt (parameters
and results). If that file exists the session is skipped unless --force is given; redoing
also discards any curation done in the Suite2p GUI since.
Suite2p writes into a temporary folder first; plane0 is only changed after it succeeded.

Run in the suite2p_0146 environment (Suite2p 0.14.6, cellpose 4.1.1, CUDA PyTorch):
    conda activate X:\\conda\\envs\\suite2p_0146
    python X:\\Boaz_CA\\Suite2p_Ca_Analysis\\cellpose_resegment.py <...\\output\\suite2p\\plane0> --um-per-px 0.85
"""
import argparse
import hashlib
import json
import os
import shutil
import sys
import tempfile
import warnings
from datetime import datetime

import numpy as np

IMAGES = {'mean': 2, 'max': 4, 'enhanced': 3, 'ratio': 1}   # -> Suite2p ops['anatomical_only']
ERODE_MAX_UM_PER_PX = 1.2   # shrink masks by 1 px only at this pixel size or finer
ERODE_MIN_PIX = 15          # keep a ROI's full mask if shrinking would leave fewer pixels
MARKER = 'cellpose_resegmentation.txt'
NPY_OUT = ('stat.npy', 'F.npy', 'Fneu.npy', 'spks.npy', 'iscell.npy', 'iscell_classifier.npy')


def md5(path, chunk=1 << 24):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(chunk), b''):
            h.update(b)
    return h.hexdigest()


def install_shrink(suite2p, enabled, log):
    """Wrap Suite2p's detection step so extraction, classification and deconvolution all
    run on masks shrunk by 1 px."""
    from suite2p.detection.stats import roi_stats
    from scipy.ndimage import binary_erosion
    detect = suite2p.detection.detection_wrapper

    def detect_and_shrink(f_reg, *a, **kw):
        ops, stat = detect(f_reg, *a, **kw)
        if not enabled or len(stat) == 0:
            return ops, stat
        Ly, Lx = ops['Ly'], ops['Lx']
        n_before = n_after = kept_full = 0
        for s in stat:
            m = np.zeros((Ly, Lx), bool)
            m[s['ypix'], s['xpix']] = True
            k = binary_erosion(m)[s['ypix'], s['xpix']]
            n_before += len(k)
            if k.sum() >= ERODE_MIN_PIX:
                s['ypix'], s['xpix'], s['lam'] = s['ypix'][k], s['xpix'][k], s['lam'][k]
                s.pop('med', None)  # recomputed by roi_stats
            else:
                kept_full += 1
            n_after += len(s['ypix'])
        stat = roi_stats(stat, Ly, Lx, aspect=ops.get('aspect'), diameter=ops.get('diameter'),
                         max_overlap=ops['max_overlap'], do_crop=ops.get('soma_crop', 1))
        log['shrink'] = (f'shrunk 1 px: {n_before} -> {n_after} px in total '
                         f'({kept_full} ROIs too small, kept full size)')
        print('>>>> ' + log['shrink'], flush=True)
        return ops, stat

    suite2p.detection.detection_wrapper = detect_and_shrink


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('plane0', help='Suite2p plane folder (...\\output\\suite2p\\plane0)')
    ap.add_argument('--image', choices=sorted(IMAGES), default='mean')
    ap.add_argument('--diameter-um', type=float, default=0.0)
    ap.add_argument('--flow', type=float, default=1.5)
    ap.add_argument('--cellprob', type=float, default=-3.0)
    ap.add_argument('--um-per-px', type=float, default=float('nan'))
    ap.add_argument('--shrink', action='store_true',
                    help=f'trim 1 px off each mask at <= {ERODE_MAX_UM_PER_PX} um/px')
    ap.add_argument('--force', action='store_true', help=f'redo even if {MARKER} exists')
    a = ap.parse_args()

    plane0 = os.path.abspath(a.plane0)
    session = os.path.basename(os.path.dirname(os.path.dirname(os.path.dirname(plane0))))
    marker = os.path.join(plane0, MARKER)
    if os.path.exists(marker) and not a.force:
        print(f'{session}: already re-segmented with cellpose ({MARKER} present); skipping.')
        return

    um = a.um_per_px
    if a.diameter_um > 0 and not np.isfinite(um):
        sys.exit(f'{session}: --diameter-um needs the pixel size (--um-per-px), which is unknown. '
                 'Set the diameter to 0 or make the recording .nd2 readable.')
    d_px = a.diameter_um / um if a.diameter_um > 0 else 0.0
    params = {'image': a.image, 'diameter_um': a.diameter_um, 'flow_threshold': a.flow,
              'cellprob_threshold': a.cellprob, 'mask_shrink': a.shrink}
    cp_ops = dict(anatomical_only=IMAGES[a.image], diameter=d_px,
                  cellprob_threshold=a.cellprob, flow_threshold=a.flow)

    reg_file = os.path.join(plane0, 'data.bin')
    if not os.path.exists(reg_file):
        sys.exit(f'{session}: no data.bin in {plane0}. Cellpose re-segmentation needs the '
                 'registered movie (Suite2p run with delete_bin off).')
    ops = np.load(os.path.join(plane0, 'ops.npy'), allow_pickle=True).item()
    if ops.get('nchannels', 1) != 1:
        sys.exit(f'{session}: only single-channel recordings are supported.')
    n_bytes = ops['Ly'] * ops['Lx'] * ops['nframes'] * 2
    if os.path.getsize(reg_file) != n_bytes:
        sys.exit(f'{session}: data.bin is {os.path.getsize(reg_file)} bytes, ops.npy expects '
                 f'{n_bytes} (Ly x Lx x nframes x int16); not the movie this ops.npy belongs to?')
    had_mat = os.path.exists(os.path.join(plane0, 'Fall.mat'))
    save_mat_orig = ops.get('save_mat', False)

    shrink = bool(a.shrink and np.isfinite(um) and um <= ERODE_MAX_UM_PER_PX)
    log = {'shrink': ('no shrink (off)' if not a.shrink else
                      'no shrink (pixel size unknown)' if not np.isfinite(um) else
                      f'no shrink ({um:.2f} um/px > {ERODE_MAX_UM_PER_PX})')}

    warnings.filterwarnings('ignore')
    # Suite2p imports matplotlib. Launched from a Jupyter kernel, MPLBACKEND is inherited as
    # the kernel's inline backend, which this environment doesn't have (import fails); no
    # figures are drawn here, so use the non-interactive one.
    os.environ['MPLBACKEND'] = 'Agg'
    import suite2p
    from suite2p import io as s2p_io
    from cellpose import core
    install_shrink(suite2p, shrink, log)
    print(f'{session}: cellpose re-segmentation on {"GPU" if core.use_gpu() else "CPU"} | '
          f'image {a.image} | cell diameter ' +
          (f'{a.diameter_um:g} um = {d_px:.1f} px' if d_px else 'auto (no rescaling)') +
          f' | flow {a.flow:g} | cellprob {a.cellprob:g} | {um:.3f} um/px, '
          f'{"1 px mask shrink" if shrink else "no mask shrink"}', flush=True)

    h0 = md5(reg_file)
    tmp = tempfile.mkdtemp(prefix='cellpose_reseg_')
    try:
        ops.update(reg_file=reg_file, do_registration=0, roidetect=True, spikedetect=True,
                   do_regmetrics=False, use_builtin_classifier=True, classifier_path='',
                   delete_bin=False, move_bin=False, save_mat=False, save_NWB=False,
                   fast_disk=tmp, save_path0=tmp, save_folder='suite2p', **cp_ops)
        for k in ('raw_file', 'reg_file_chan2', 'raw_file_chan2'):
            ops.pop(k, None)
        ops_tmp = os.path.join(tmp, 'ops.npy')
        np.save(ops_tmp, ops)
        suite2p.run_plane(ops, ops_path=ops_tmp)

        if md5(reg_file) != h0:
            sys.exit(f'{session}: data.bin changed during the run -- plane0 NOT updated.')
        missing = [f for f in NPY_OUT[:-1] if not os.path.exists(os.path.join(tmp, f))]
        if missing:
            sys.exit(f'{session}: Suite2p produced no {missing} (no ROIs found?) -- plane0 NOT updated.')

        ic = np.load(os.path.join(tmp, 'iscell.npy'))
        np.save(os.path.join(tmp, 'iscell_classifier.npy'), ic)
        ic_all = ic.copy()
        ic_all[:, 0] = 1
        np.save(os.path.join(tmp, 'iscell.npy'), ic_all)

        # ops: point every path back at the session folder, record what was done
        ops = np.load(ops_tmp, allow_pickle=True).item()
        st = np.load(os.path.join(tmp, 'stat.npy'), allow_pickle=True)
        d_med = np.median([2 * np.sqrt(len(s['ypix']) / np.pi) for s in st])
        when = datetime.now().strftime('%Y-%m-%d %H:%M')
        summary = (f'{len(st)} ROIs (built-in classifier: {int(ic[:, 0].sum())} cells) | median eq. '
                   f'diameter {d_med:.1f} px' + (f' = {d_med * um:.1f} um' if np.isfinite(um) else '') +
                   f' | {log["shrink"]} | data.bin unchanged')
        ops.update(reg_file=reg_file, save_path=plane0, ops_path=os.path.join(plane0, 'ops.npy'),
                   fast_disk=plane0, save_path0=os.path.dirname(os.path.dirname(plane0)),
                   save_folder='suite2p', save_mat=save_mat_orig,
                   cellpose_resegmentation=dict(params, date=when, um_per_px=um, diameter_px=d_px,
                                                mask_shrink_1px=shrink, summary=summary))
        np.save(os.path.join(tmp, 'ops.npy'), ops)

        # replace the previous segmentation in plane0
        for f in NPY_OUT + ('ops.npy',):
            shutil.copyfile(os.path.join(tmp, f), os.path.join(plane0, f))
        if had_mat:
            s2p_io.save_mat(ops, st, np.load(os.path.join(plane0, 'F.npy')),
                            np.load(os.path.join(plane0, 'Fneu.npy')),
                            np.load(os.path.join(plane0, 'spks.npy')), ic_all, [])
    finally:
        shutil.rmtree(tmp, ignore_errors=True)

    with open(marker, 'w', encoding='utf-8') as fh:
        fh.write(
            f'Cellpose re-segmentation, {when}, by cellpose_resegment.py\n'
            f'Session: {session}\n'
            f'params: {json.dumps(params)}\n'
            f'Suite2p {suite2p.version} ops: {cp_ops} (diameter in px; 0 = no rescaling)\n'
            f'Pixel size: {um:.3f} um/px; ' +
            (f'1 px mask shrink if <= {ERODE_MAX_UM_PER_PX} um/px '
             f'(ROI kept full size if < {ERODE_MIN_PIX} px would remain)\n' if a.shrink else
             'mask shrink off (full cellpose masks)\n') +
            f'iscell.npy: every ROI = cell (column 1 = classifier probability); '
            f'iscell_classifier.npy = built-in classifier labels\n'
            f'Result: {summary}\n'
            f'The previous segmentation in this folder was replaced. While this file exists the\n'
            f'notebook does not re-segment unless RERUN_CELLPOSE = True (discards GUI curation).\n')
    print(f'#### {session}: {summary}', flush=True)
    print(f'#### plane0 updated; parameters written to {MARKER}', flush=True)


if __name__ == '__main__':
    main()
