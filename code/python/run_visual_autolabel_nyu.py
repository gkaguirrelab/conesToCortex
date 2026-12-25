"""Apply the Benson, Song et al. (2025) V1-V3 CNNs to the NYU Retinotopy Dataset.

The one non-MATLAB step of conesToCortex: the CNNs are PyTorch models run by
the visual_autolabel package (github.com/noahbenson/visual-autolabel, commit
d89fa8e; paper bioRxiv 10.1101/2025.05.16.654503). The labels it writes are
read in MATLAB by addCNNLabels.

Environment (Python 3.12):
    python3.12 -m venv <env>
    <env>/bin/pip install torch torchvision matplotlib pandas "neuropythy>=0.12.16"
    <env>/bin/pip install --no-deps -e <clone of visual-autolabel>

Inputs:
    <nyu_root>   nyuDataRoot(): the local NYU copy. Besides the files
                 loadNYUSubject reads, needs freesurfer/<s>/surf/{lh,rh}.
                 {curv,sulc,thickness,sphere,area.mid} and mri/ribbon.mgz.
    <model_dir>  models/{anat,func,fnyu}_area/ from OSF c49dv
                 (TOME_c2cx/externalData/benson2025_osf_c49dv/models).
    <out_dir>    cmfResultsDir("cnn","nyu") = results/cmf/nyu/cnn.

usage: python -I run_visual_autolabel_nyu.py <nyu_root> <model_dir> <out_dir> [sid ...]

Writes <out_dir>/<sid>/{lh,rh}.<model>_varea.mgz (0 outside, 1-3 = V1-V3) for
models anat (anatomy only, HCP-trained), func (anatomy + pRF, HCP-trained,
NYU y as stored = vistasoft y-down, as in the paper), funcYup (the same model
with y flipped to point up, as in HCP) and fnyu (func retrained on 34 NYU
subjects; 9 held out). Input images are cached in <out_dir>/_cache/{raw,yup};
the flipped-y run shares every feature but prf_y.
About 4 min per subject per model on one CPU core.
"""

import os, sys
import numpy as np
import neuropythy as ny
import nibabel as nib
import pimms

nyu_root, model_dir, out_dir = sys.argv[1:4]
only = sys.argv[4:]

import visual_autolabel.benson2025.config as cfg
cfg.model_cache_path = model_dir
from visual_autolabel.benson2025.nyu import _datasets as D
from visual_autolabel.benson2025.nyu import _core as C
from visual_autolabel.benson2025.analysis import unet

pp = ny.util.pseudo_path(nyu_root)
# Build feature images in this process: macOS spawns subprocesses, and
# pickling the subject forces loading of label files not present locally.
from visual_autolabel.image import _data as ID
def _mpcall_inline(self, fn, args, multiproc=Ellipsis, timeout=Ellipsis):
    fn(*args)
for cls in vars(ID).values():
    if isinstance(cls, type) and '_mpcall' in vars(cls):
        cls._mpcall = _mpcall_inline
# The local copy holds only surf/ (no mri/, label/), so skip neuropythy's
# subject-folder check for NYU subjects.
_fs_subject = ny.freesurfer_subject
def _fs_subject_nocheck(path, *args, **kw):
    if not isinstance(path, str):
        kw.setdefault('check_path', False)
    return _fs_subject(path, *args, **kw)
ny.freesurfer_subject = _fs_subject_nocheck
FLIP_Y = {'flag': False}

orig_load = D.NYUImageCache.load_subject
def load_subject(sid):
    sub = orig_load(sid, path=pp)
    if not FLIP_Y['flag']:
        return sub
    hs = {h: sub.hemis[h].with_prop(prf_y=-np.asarray(sub.hemis[h].prop('prf_y')))
          for h in ('lh', 'rh')}
    return sub.with_hemi(hs)

def set_subjects():
    D.NYUImageCache.subjects = pimms.lazy_map(
        {s: ny.util.curry(load_subject, s) for s in D.NYUImageCache.subject_list})

sids = list(cfg.nyu_sids) if not only else only

# Input-image cache: the flipped-y run shares every feature but prf_y.
cache_root = os.path.join(out_dir, '_cache')
shared = ('x', 'y', 'z', 'curvature', 'convexity', 'thickness',
          'surface_area', 'prf_x', 'prf_sigma', 'prf_cod', 'V1', 'V2', 'V3')
for f in shared:
    os.makedirs(os.path.join(cache_root, 'raw', f), exist_ok=True)
os.makedirs(os.path.join(cache_root, 'yup'), exist_ok=True)
for f in shared:
    link = os.path.join(cache_root, 'yup', f)
    if not os.path.lexists(link):
        os.symlink(os.path.join('..', 'raw', f), link)
runs = [('anat', 'anat', False), ('func', 'func', False),
        ('funcYup', 'func', True), ('fnyu', 'fnyu', False)]
for (tag, inp, flip) in runs:
    FLIP_Y['flag'] = flip
    set_subjects()
    mdl = unet(inp, 'area', 'model', model_cache_path=model_dir)
    mdl.eval()
    cache = os.path.join(cache_root, 'yup' if flip else 'raw')
    ds = C.dataset(inp, 'area', sids=sids, cache_path=cache)
    for sid in sids:
        targ = next(t for t in ds.targets if t['subject'] == sid)
        sub = D.NYUImageCache.subjects[sid]
        os.makedirs(os.path.join(out_dir, sid), exist_ok=True)
        for h in ('lh', 'rh'):
            view = {'hemisphere': h}
            fmap = ds.image_cache.get_flatmap(targ, view=view)
            import torch
            with torch.no_grad():
                lbl = ds.predlabels(targ, mdl, view=view,
                                    labelsets={'visual_area': slice(0, 3)})
            lbl = np.asarray(lbl['visual_area'])
            full = np.zeros(sub.hemis[h].vertex_count, dtype=np.int32)
            full[fmap.labels] = lbl
            fn = os.path.join(out_dir, sid, f'{h}.{tag}_varea.mgz')
            nib.save(nib.MGHImage(full.reshape(-1, 1, 1), np.eye(4)), fn)
        print(tag, sid, [int((full == k).sum()) for k in (1, 2, 3)], flush=True)
print('done', flush=True)
