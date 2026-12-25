"""Apply the Benson, Song et al. (2025) V1-V3 CNNs to the TOME subjects.

Companion of run_visual_autolabel_nyu.py (same environment; see its header).
Uses the NYU dataset classes of visual_autolabel with the subject loader
swapped for one that reads TOME data.

Inputs:
    <tome_root>  TOME_c2cx/retinotopicMaps. Per subject: surf/{lh,rh}.
                 {white,pial,sphere,sphere.reg,curv,sulc,thickness,area.mid},
                 mri/ribbon.mgz, and empiricalPRF/{L,R}_<s>_{angle,eccen,
                 sigma,R2}_map.mgz (forwardmodel fits interpolated to the
                 native surface; neuropythy polar angle, 0 = UVM).
    <model_dir>  models/{anat,func,fnyu}_area/ from OSF c49dv
                 (TOME_c2cx/externalData/benson2025_osf_c49dv/models).
    <out_dir>    cmfResultsDir("cnn","tome") = results/cmf/cnn.

usage: python -I run_visual_autolabel_tome.py <tome_root> <model_dir> <out_dir> [subject ...]

Writes <out_dir>/<s>/{lh,rh}.<model>_varea.mgz (0 outside, 1-3 = V1-V3):
    anat   anatomy only, HCP-trained
    func   anatomy + pRF, HCP-trained; pRF y points up, as in HCP
    fnyu   anatomy + pRF, retrained on NYU; y points down, as NYU's
           vistasoft maps were fed in training
prf_x, prf_y come from the empirical angle and eccentricity
(x = ecc sin(angle), y = ecc cos(angle)); prf_cod is R2; prf_sigma is sigma.
NaNs (vertices outside the forwardmodel mask) become 0, as for NYU.
"""
import os, sys
import numpy as np
import neuropythy as ny
import nibabel as nib
import pimms

tome_root, model_dir, out_dir = sys.argv[1:4]
only = sys.argv[4:]

import visual_autolabel.benson2025.config as cfg
cfg.model_cache_path = model_dir
from visual_autolabel.benson2025.nyu import _datasets as D
from visual_autolabel.benson2025.nyu import _core as C
from visual_autolabel.benson2025.analysis import unet

# Build feature images in this process: macOS spawns subprocesses, and
# pickling the subject forces loading of label files not present locally.
from visual_autolabel.image import _data as ID
def _mpcall_inline(self, fn, args, multiproc=Ellipsis, timeout=Ellipsis):
    fn(*args)
for cls in vars(ID).values():
    if isinstance(cls, type) and '_mpcall' in vars(cls):
        cls._mpcall = _mpcall_inline

if only:
    sids = list(only)
else:
    sids = sorted(d for d in os.listdir(tome_root)
                  if d.startswith('TOME_') and
                  os.path.isfile(os.path.join(tome_root, d, 'mri', 'ribbon.mgz')))

Y_DOWN = {'flag': False}

def load_subject(sid):
    sub = ny.freesurfer_subject(os.path.join(tome_root, sid), check_path=False)
    hs = {}
    for (h, tag) in (('lh', 'L'), ('rh', 'R')):
        hem = sub.hemis[h]
        rd = lambda p: np.asarray(nib.load(os.path.join(
            tome_root, sid, 'empiricalPRF', f'{tag}_{sid}_{p}_map.mgz')).dataobj,
            dtype=float).flatten()
        ang, ecc, sig, r2 = rd('angle'), rd('eccen'), rd('sigma'), rd('R2')
        assert ang.size == hem.vertex_count
        x = ecc * np.sin(np.deg2rad(ang))
        y = ecc * np.cos(np.deg2rad(ang))
        if Y_DOWN['flag']:
            y = -y
        hs[h] = hem.with_prop(
            prf_x=x, prf_y=y, prf_radius=sig, prf_variance_explained=r2,
            prf_eccentricity=ecc, prf_polar_angle=ang,
            visual_area=np.zeros(hem.vertex_count, dtype=int))
    return sub.with_hemi(hs)

def set_subjects():
    D.NYUImageCache.subject_list = tuple(sids)
    D.NYUImageCache.subjects = pimms.lazy_map(
        {s: ny.util.curry(load_subject, s) for s in sids})

# Input-image cache: the y-down run shares every feature but prf_y.
cache_root = os.path.join(out_dir, '_cache')
shared = ('x', 'y', 'z', 'curvature', 'convexity', 'thickness',
          'surface_area', 'prf_x', 'prf_sigma', 'prf_cod', 'V1', 'V2', 'V3')
for f in shared:
    os.makedirs(os.path.join(cache_root, 'up', f), exist_ok=True)
os.makedirs(os.path.join(cache_root, 'down'), exist_ok=True)
for f in shared:
    link = os.path.join(cache_root, 'down', f)
    if not os.path.lexists(link):
        os.symlink(os.path.join('..', 'up', f), link)

import torch
runs = [('anat', 'anat', False), ('func', 'func', False), ('fnyu', 'fnyu', True)]
for (tag, inp, down) in runs:
    Y_DOWN['flag'] = down
    set_subjects()
    mdl = unet(inp, 'area', 'model', model_cache_path=model_dir)
    mdl.eval()
    cache = os.path.join(cache_root, 'down' if down else 'up')
    ds = C.dataset(inp, 'area', sids=sids, cache_path=cache)
    for sid in sids:
        targ = next(t for t in ds.targets if t['subject'] == sid)
        sub = D.NYUImageCache.subjects[sid]
        os.makedirs(os.path.join(out_dir, sid), exist_ok=True)
        for h in ('lh', 'rh'):
            view = {'hemisphere': h}
            fmap = ds.image_cache.get_flatmap(targ, view=view)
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
