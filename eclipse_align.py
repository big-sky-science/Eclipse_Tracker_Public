#!/usr/bin/env python3
"""
eclipse_align.py -- re-centre a Vespera II solar-eclipse image sequence and
export 16:9 frames ready to drop into Premiere Pro as an image sequence.

How it finds the centre
-----------------------
Centroids are useless here: as the Moon eats into the Sun the bright blob's
centre of mass slides away from the Sun's true centre, so the movie would
lurch exactly as the eclipse deepens.  Instead the *solar limb* is fitted:

  1. Coarse pass on a 1/4-scale grey image: threshold, take the largest blob,
     then keep only the contour points that lie on its convex hull.  The Moon's
     bite is concave, so this throws the lunar limb away and leaves a clean arc
     of solar limb.  Robust (MAD-rejecting) circle fit -> approximate centre.
  2. Refine pass at full resolution: cast rays outward from the coarse centre,
     but only into the angular sectors the coarse pass proved contain solar
     limb.  On each ray take the sub-pixel radius of steepest brightness
     fall-off -- an exposure-independent edge locator that does not care that
     the camera re-exposed between frames.
  3. Fit an axis-aligned ellipse, not a circle.  Near the horizon differential
     refraction squashes the disc by several percent, and forcing a circle onto
     a flattened *arc* drags the fitted centre sideways by 10-15 px.  Frames
     with a long arc measure the flattening; that measurement is smoothed over
     the whole sequence and then pinned while re-fitting every frame, which is
     what keeps a thin crescent's short arc well conditioned.

Totality is handled separately.  Well-exposed frames show a corona ring closed
around the dark lunar disc, which is found as a hole; short-exposure frames show
only an arc of inner corona and are re-measured against the lunar limb (a rising
edge instead of a falling one).  The arbiter is the solar fit itself: with no
photosphere showing there is nothing for it to lock onto, so a solar fit landing
on an absurd radius is the signature of totality.

Frames the camera blanked out, and frames whose fit was rejected while the mount
was being knocked about, are left out of the render (--keep-blank overrides).

Sanity check on the reference data set (4145 frames, 17:15 to 19:03): the fitted
solar semi-major axis came out 396.21 +/- 0.93 px over 3925 independently
measured frames.  The Sun's angular size does not change, so that spread is the
measurement error.

Usage
-----
    python eclipse_align.py --input  "F:/Repos/Eclipse_tracker/Test Images" \
                            --output "F:/Repos/Eclipse_tracker/aligned"

    # detect only, inspect centres.csv before committing to a render
    python eclipse_align.py -i ... -o ... --detect-only

    # tighter framing (Sun fills a third of the frame height) at UHD
    python eclipse_align.py -i ... -o ... --fov 3 --out-size 3840x2160

    # re-render with different framing, reusing the measured centres
    python eclipse_align.py -i ... -o ... --centres out/centres.csv --fov 2

Required Notice: Copyright 2026 Rick Thomas
Licensed under the PolyForm Noncommercial License 1.0.0 -- free for personal,
hobby, educational and other noncommercial use.  See LICENSE.md.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import math
import multiprocessing as mp
import os
import re
import sys

import cv2
import numpy as np

IMAGE_EXTS = ('.jpg', '.jpeg', '.png', '.tif', '.tiff')
TS_RE = re.compile(r'(\d{4}-\d{2}-\d{2})_(\d{2}-\d{2}-\d{2})')


# --------------------------------------------------------------------------- #
# geometry helpers
# --------------------------------------------------------------------------- #

def fit_circle(x, y):
    """Kasa algebraic circle fit.  Returns (cx, cy, r)."""
    A = np.c_[x, y, np.ones(len(x))]
    b = x * x + y * y
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    cx, cy = sol[0] / 2.0, sol[1] / 2.0
    r2 = sol[2] + cx * cx + cy * cy
    return cx, cy, math.sqrt(max(r2, 1e-9))


def fit_circle_robust(x, y, iters=5, k=2.5):
    """Circle fit with iterative MAD-based outlier rejection."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    cx, cy, r = fit_circle(x, y)
    keep = np.ones(len(x), bool)
    for _ in range(iters):
        d = np.hypot(x - cx, y - cy) - r
        med = np.median(d)
        s = 1.4826 * np.median(np.abs(d - med)) + 1e-3
        new = np.abs(d - med) < k * s
        if new.sum() < 12 or np.array_equal(new, keep):
            keep = new if new.sum() >= 12 else keep
            break
        keep = new
        cx, cy, r = fit_circle(x[keep], y[keep])
    d = np.hypot(x[keep] - cx, y[keep] - cy) - r
    return cx, cy, r, int(keep.sum()), float(np.sqrt(np.mean(d * d)))


def fit_ellipse_aa(x, y, kfix=None):
    """Axis-aligned ellipse fit: (x-cx)^2 + k (y-cy)^2 = a^2, b = a/sqrt(k).

    Near the horizon differential refraction squashes the disc vertically by
    several percent.  An alt-az mount keeps the sky's vertical along the sensor
    column, so an axis-aligned ellipse is the right model -- and forcing a
    circle onto a flattened *arc* pulls the fitted centre sideways.

    kfix pins the flattening (3 free parameters instead of 4), which is what
    keeps short arcs near totality stable.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    if kfix is None:
        # x^2 + k y^2 + Bx + Cy + D = 0
        M = np.c_[y * y, x, y, np.ones(len(x))]
        sol, *_ = np.linalg.lstsq(M, -x * x, rcond=None)
        k, B, C, D = sol
        if not np.isfinite(k) or k <= 0.2 or k > 5.0:
            return None
        cx, cy = -B / 2.0, -C / (2.0 * k)
        a2 = cx * cx + k * cy * cy - D
    else:
        # x^2 + k y^2 = 2cx.x + 2k.cy.y + (a^2 - cx^2 - k.cy^2)
        k = float(kfix)
        M = np.c_[x, y, np.ones(len(x))]
        sol, *_ = np.linalg.lstsq(M, x * x + k * y * y, rcond=None)
        cx, cy = sol[0] / 2.0, sol[1] / (2.0 * k)
        a2 = sol[2] + cx * cx + k * cy * cy
    if not np.isfinite(a2) or a2 <= 1.0:
        return None
    a = math.sqrt(a2)
    return cx, cy, a, a / math.sqrt(k), k


def ellipse_resid(x, y, cx, cy, a, k):
    """Approximate radial residual of each point from the ellipse, in pixels."""
    rho = np.sqrt((x - cx) ** 2 + k * (y - cy) ** 2)
    return rho - a


def fit_ellipse_robust(x, y, kfix=None, iters=5, thr=2.5):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    f = fit_ellipse_aa(x, y, kfix)
    if f is None:
        return None
    cx, cy, a, b, k = f
    keep = np.ones(len(x), bool)
    for _ in range(iters):
        d = ellipse_resid(x, y, cx, cy, a, k)
        med = np.median(d)
        s = 1.4826 * np.median(np.abs(d - med)) + 1e-3
        new = np.abs(d - med) < thr * s
        if new.sum() < 15 or np.array_equal(new, keep):
            break
        keep = new
        f = fit_ellipse_aa(x[keep], y[keep], kfix)
        if f is None:
            return None
        cx, cy, a, b, k = f
    d = ellipse_resid(x[keep], y[keep], cx, cy, a, k)
    return cx, cy, a, b, k, int(keep.sum()), float(np.sqrt(np.mean(d * d)))


# --------------------------------------------------------------------------- #
# detection
# --------------------------------------------------------------------------- #

N_RAYS = 720


def _sector_mask(pts, cx, cy, n=N_RAYS, erode=3):
    """Angular bins (n of them) covered by the limb points.

    The points are sampled unevenly, so close the one-bin sampling gaps before
    eroding; erosion then only trims the genuine sector ends (the cusps, where
    the edge is unreliable).
    """
    ang = np.arctan2(pts[:, 1] - cy, pts[:, 0] - cx)
    idx = ((ang + math.pi) / (2 * math.pi) * n).astype(int) % n
    m = np.zeros(n, np.uint8)
    m[idx] = 1
    tile = np.tile(m, 3)[None, :]
    tile = cv2.morphologyEx(tile, cv2.MORPH_CLOSE,
                            np.ones((1, 2 * erode + 5), np.uint8))
    if erode > 0:
        tile = cv2.erode(tile, np.ones((1, 2 * erode + 1), np.uint8))
    return tile[0][n:2 * n].astype(bool)


def _refine(g32, cx, cy, r, sector, rising, bands=(0.25, 0.10), step=0.25,
            min_rel_grad=0.30):
    """Sub-pixel limb fit at full resolution using steepest-gradient edges.

    `rising` selects which way the limb steps: False for the solar limb (bright
    disc inside, sky outside), True for the lunar limb at totality (dark disc
    inside, corona outside).
    """
    ok = None
    for band in bands:
        th_all = (np.arange(N_RAYS) + 0.5) / N_RAYS * 2 * math.pi - math.pi
        use = np.where(sector)[0]
        if len(use) < 24:
            return None
        th = th_all[use]
        rr = np.arange(max(2.0, r * (1 - band)), r * (1 + band) + step, step)
        if len(rr) < 9:
            return None
        xs = (cx + np.cos(th)[:, None] * rr[None, :]).astype(np.float32)
        ys = (cy + np.sin(th)[:, None] * rr[None, :]).astype(np.float32)
        v = cv2.remap(g32, xs, ys, cv2.INTER_LINEAR,
                      borderMode=cv2.BORDER_REPLICATE)
        v = cv2.GaussianBlur(v, (5, 1), 0)      # (w, h): smooths along the ray
        d = np.gradient(v, axis=1)
        grad = d if rising else -d

        j = np.arange(len(th))
        k = np.argmax(grad[:, 2:-2], axis=1) + 2
        y0, y1, y2 = grad[j, k - 1], grad[j, k], grad[j, k + 1]
        den = y0 - 2 * y1 + y2
        sub = np.where(np.abs(den) > 1e-9, 0.5 * (y0 - y2) / np.where(np.abs(den) > 1e-9, den, 1.0), 0.0)
        r_hat = rr[k] + np.clip(sub, -1, 1) * step

        ok = (y1 > min_rel_grad * np.median(y1)) & (y1 > 0)
        if ok.sum() < 24:
            return None
        px = cx + np.cos(th[ok]) * r_hat[ok]
        py = cy + np.sin(th[ok]) * r_hat[ok]
        cx, cy, r, n_in, rms = fit_circle_robust(px, py)
        sector = _sector_mask(np.c_[px, py], cx, cy, erode=1)
    return cx, cy, r, n_in, rms, px, py


def _largest_blob(gs, thr):
    m = (gs > thr).astype(np.uint8)
    m = cv2.morphologyEx(m, cv2.MORPH_CLOSE, np.ones((5, 5), np.uint8))
    nlab, lab, stats, _ = cv2.connectedComponentsWithStats(m, 8)
    if nlab < 2:
        return None, 0
    k = 1 + int(np.argmax(stats[1:, cv2.CC_STAT_AREA]))
    return (lab == k).astype(np.uint8), int(stats[k, cv2.CC_STAT_AREA])


def detect(path, scale=4, min_signal=20, mode='auto'):
    """Locate the Sun (or, at totality, the Moon) in one frame.

    mode='auto'  decide from the frame itself
    mode='ring'  force lunar-limb mode: for totality frames whose exposure is
                 too short to close a corona ring around the disc, so the
                 automatic hole test cannot see it

    Returns a dict with cx, cy, r in full-resolution pixel coordinates.
    """
    img = cv2.imread(path, cv2.IMREAD_COLOR)
    if img is None:
        return dict(kind='unreadable', cx=float('nan'), cy=float('nan'),
                    r=float('nan'), n=0, rms=float('nan'), sky=0.0, peak=0.0)
    h, w = img.shape[:2]
    g = img.max(axis=2)                       # max channel: crisp limb under any colour cast
    g32 = g.astype(np.float32)

    sky = float(np.median(g[::4, ::4]))
    peak = float(cv2.GaussianBlur(g32, (0, 0), 1.0).max())
    base = dict(kind='blank', w=w, h=h, sky=sky, peak=peak,
                cx=float('nan'), cy=float('nan'), r=float('nan'),
                n=0, rms=float('nan'), refined=0)
    if peak - sky < min_signal:
        return base

    gs = cv2.resize(g, None, fx=1.0 / scale, fy=1.0 / scale,
                    interpolation=cv2.INTER_AREA)

    # low threshold: a fully exposed corona closes a ring around the dark Moon
    blob, area = _largest_blob(gs, sky + 0.12 * (peak - sky))
    hole = None
    if blob is not None and area > 20:
        cnts, hier = cv2.findContours(blob, cv2.RETR_CCOMP, cv2.CHAIN_APPROX_NONE)
        outer_lo = max(cnts, key=cv2.contourArea)
        cand = [c for c, hh in zip(cnts, hier[0])
                if hh[3] != -1 and cv2.contourArea(c) > 0.08 * cv2.contourArea(outer_lo)]
        if cand:
            hole = max(cand, key=cv2.contourArea)

    if hole is not None:                                  # totality, corona closed
        pts = hole[:, 0, :].astype(np.float64) * scale
        kind, rising = 'totality', True
    elif mode == 'ring':                                  # totality, thin arc only
        if blob is None or area < 20:
            return base
        cnts, _ = cv2.findContours(blob, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
        outer = max(cnts, key=cv2.contourArea)
        pts = outer[:, 0, :].astype(np.float64) * scale
        kind, rising = 'totality', True
    else:                                                 # partial / uneclipsed
        blob, area = _largest_blob(gs, sky + 0.35 * (peak - sky))
        if blob is None or area < 20:
            return base
        cnts, _ = cv2.findContours(blob, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_NONE)
        outer = max(cnts, key=cv2.contourArea)
        # keep only contour points on the convex hull: the Moon's bite is
        # concave, so this discards the lunar limb and leaves solar limb only
        hull = cv2.convexHull(outer)
        p = outer[:, 0, :].astype(np.float64)
        dist = np.array([cv2.pointPolygonTest(hull, (float(a), float(b)), True)
                         for a, b in p])
        pts = p[np.abs(dist) < 1.5] * scale
        kind, rising = 'partial', False
        if len(pts) < 20:
            return base

    cx, cy, r, n, rms = fit_circle_robust(pts[:, 0], pts[:, 1])
    if not (10 < r < max(w, h)):
        return base
    res = dict(base, kind=kind, cx=cx, cy=cy, r=r, n=n, rms=rms, refined=0,
               arc=0.0, flat=0.0, limb=None)

    sector = _sector_mask(pts, cx, cy, erode=3)
    fine = _refine(g32, cx, cy, r, sector, rising)
    if fine is None:
        return res
    fcx, fcy, fr, fn, frms, px, py = fine
    if abs(fr - r) > 0.30 * r or math.hypot(fcx - cx, fcy - cy) > 0.30 * r:
        return res

    arc = float(_sector_mask(np.c_[px, py], fcx, fcy, erode=0).sum()) / N_RAYS * 360.0
    res.update(cx=fcx, cy=fcy, r=fr, n=fn, rms=frms, refined=len(px), arc=arc,
               limb=np.c_[px, py].astype(np.float32))

    # Free ellipse fit, but only where the arc is long enough to constrain it.
    # Short arcs get the flattening pinned later, once the whole sequence is in.
    if arc >= 200.0:
        e = fit_ellipse_robust(px, py)
        if e is not None:
            ecx, ecy, ea, eb, ek, en, erms = e
            if 0.85 < eb / ea < 1.02 and abs(ea - fr) < 0.2 * fr:
                res.update(cx=ecx, cy=ecy, r=ea, n=en, rms=erms,
                           flat=1.0 - eb / ea)
    return res


def _detect_worker(args):
    i, path, scale, min_signal, mode = args
    try:
        d = detect(path, scale, min_signal, mode)
    except Exception as exc:                    # never lose the batch to one frame
        d = dict(kind='error', err=str(exc), cx=float('nan'), cy=float('nan'),
                 r=float('nan'), n=0, rms=float('nan'), sky=0.0, peak=0.0,
                 refined=0)
    d['i'] = i
    d['file'] = os.path.basename(path)
    return d


# --------------------------------------------------------------------------- #
# track clean-up
# --------------------------------------------------------------------------- #

def running_median(t, v, win=61):
    """Robust smoother over an unevenly sampled series (v ordered by t)."""
    n = len(v)
    out = np.empty(n)
    half = max(1, win // 2)
    for i in range(n):
        lo, hi = max(0, i - half), min(n, i + half + 1)
        out[i] = np.median(v[lo:hi])
    return out


def apply_flattening(rows, min_arc=200.0, max_flat=0.15, win=61):
    """Pin the refraction flattening from long arcs, then re-fit every frame.

    The Sun's true angular radius does not change, so any frame-to-frame wobble
    in the fitted semi-major axis is measurement error.  Solving each frame for
    (cx, cy, a) with the flattening held at the sequence-wide value makes even
    a thin crescent's short arc well conditioned.
    """
    have = [r for r in rows if r.get('limb') is not None]
    ref = [r for r in have
           if r.get('arc', 0) >= min_arc and 0.0 <= r.get('flat', 0) <= max_flat]
    if len(ref) < 5:
        return 0, None
    t0 = rows[0]['time']
    tr = np.array([(r['time'] - t0).total_seconds() for r in ref])
    fr = np.array([r['flat'] for r in ref])
    order = np.argsort(tr)
    tr, fr = tr[order], fr[order]
    fs = running_median(tr, fr, win)

    ta = np.array([(r['time'] - t0).total_seconds() for r in have])
    fa = np.interp(ta, tr, fs)

    n_done = 0
    for r, f in zip(have, fa):
        k = 1.0 / (1.0 - f) ** 2
        p = r['limb']
        e = fit_ellipse_robust(p[:, 0], p[:, 1], kfix=k)
        if e is None:
            continue
        cx, cy, a, b, _k, nn, rms = e
        if abs(a - r['r']) > 0.25 * r['r']:
            continue
        r.update(cx=cx, cy=cy, r=a, n=nn, rms=rms, flat=f)
        n_done += 1
    return n_done, (tr, fs)


def frame_time(name, fallback_index):
    m = TS_RE.search(name)
    if m:
        return dt.datetime.strptime(m.group(1) + ' ' + m.group(2),
                                    '%Y-%m-%d %H-%M-%S')
    return dt.datetime.fromtimestamp(0) + dt.timedelta(seconds=fallback_index)


def clean_track(rows, radius_tol=0.04, max_rate=40.0, smooth='auto',
                interp_gap=12.0, interp_move=40.0, step_px=12.0):
    """Reject bad fits, interpolate the gaps, optionally median-smooth.

    Adds to every row: 'ok' (detection trusted), 'blank' (no usable signal),
    'usable' (safe to render), 'ax'/'ay' (the centre actually used).

    A frame whose fit was rejected is only worth rendering if its centre can be
    interpolated confidently -- neighbours close in time and barely moving.
    Around the filter change the mount was knocked hundreds of pixels between
    consecutive frames, and guessing a centre there would just throw the Sun
    across the screen.
    """
    n = len(rows)
    t = np.array([(r['time'] - rows[0]['time']).total_seconds() for r in rows])
    cx = np.array([r.get('cx', np.nan) for r in rows], float)
    cy = np.array([r.get('cy', np.nan) for r in rows], float)
    rad = np.array([r.get('r', np.nan) for r in rows], float)
    kind = np.array([r.get('kind', 'blank') for r in rows])

    ok = np.isfinite(cx) & np.isfinite(cy) & np.isfinite(rad)

    # radius sanity, judged separately for the solar and the lunar limb
    for k in ('partial', 'totality'):
        sel = ok & (kind == k)
        if sel.sum() >= 5:
            med = np.median(rad[sel])
            ok &= ~(sel & (np.abs(rad - med) > radius_tol * med))

    # isolated spikes: far from BOTH neighbours -> bad fit, not a real slew
    idx = np.where(ok)[0]
    for j in range(1, len(idx) - 1):
        a, b, c = idx[j - 1], idx[j], idx[j + 1]
        dt1, dt2 = max(t[b] - t[a], 1e-3), max(t[c] - t[b], 1e-3)
        v1 = math.hypot(cx[b] - cx[a], cy[b] - cy[a]) / dt1
        v2 = math.hypot(cx[c] - cx[b], cy[c] - cy[b]) / dt2
        back = math.hypot(cx[c] - cx[a], cy[c] - cy[a]) / max(t[c] - t[a], 1e-3)
        if v1 > max_rate and v2 > max_rate and back < 0.5 * min(v1, v2):
            ok[b] = False

    if ok.sum() < 2:
        raise SystemExit('Not enough usable detections to align this sequence.')

    ax = np.interp(t, t[ok], cx[ok])
    ay = np.interp(t, t[ok], cy[ok])

    # Temporal smoothing.
    #
    # Per-frame locking is what you want when the limb is clean: the mount
    # really does twitch between frames and smoothing would put that twitch
    # back.  But in the last minutes the Sun is low, the limb boils, and the
    # fitted centre chases distortion the image itself does not have.  The fit
    # residual tells the two apart, so blend towards a local median only where
    # the residual says the limb is unreliable.
    # Where the mount was knocked, the centre steps by tens of pixels between
    # one frame and the next -- against a normal frame-to-frame drift of a
    # couple of pixels.  Smoothing across such a step drags the Sun back
    # towards where it used to be and takes several frames to catch up, which
    # is worse than not smoothing at all.  Split the track into segments at
    # those steps and never let a smoothing window span two of them.
    seg = np.zeros(n, int)
    prev, s = None, 0
    for i in range(n):
        if ok[i]:
            if prev is not None and math.hypot(cx[i] - cx[prev],
                                               cy[i] - cy[prev]) > step_px:
                s += 1
            prev = i
        seg[i] = s

    rms = np.array([r.get('rms', np.nan) for r in rows], float)
    if smooth == 'auto' or (isinstance(smooth, int) and smooth >= 3):
        win = 9 if smooth == 'auto' else (smooth | 1)
        half = win // 2
        sx, sy, wt = ax.copy(), ay.copy(), np.zeros(n)
        for i in range(n):
            sel = [j for j in range(max(0, i - half), min(n, i + half + 1))
                   if abs(t[j] - t[i]) <= 15.0        # never reach across a gap
                   and seg[j] == seg[i]]              # nor across a mount knock
            if len(sel) < 3:
                continue
            sx[i] = np.median(ax[sel])
            sy[i] = np.median(ay[sel])
            if smooth == 'auto':
                rr = rms[[j for j in sel if ok[j] and np.isfinite(rms[j])]]
                if len(rr):
                    wt[i] = np.clip((np.median(rr) - 0.7) / 0.5, 0.0, 1.0)
            else:
                wt[i] = 1.0
        ax = (1 - wt) * ax + wt * sx
        ay = (1 - wt) * ay + wt * sy
        for i, r in enumerate(rows):
            r['smoothw'] = float(wt[i])

    # how trustworthy is each interpolated centre?
    idx = np.where(ok)[0]
    for i, r in enumerate(rows):
        r['ok'] = bool(ok[i])
        r['ax'] = float(ax[i])
        r['ay'] = float(ay[i])
        r['blank'] = r.get('kind') in ('blank', 'error', 'unreadable')
        if ok[i]:
            r['usable'] = True
            continue
        j = np.searchsorted(idx, i)
        if j == 0 or j >= len(idx):                 # no bracketing detections
            r['usable'] = False
            continue
        a, c = idx[j - 1], idx[j]
        r['usable'] = (not r['blank']
                       and (t[c] - t[a]) <= interp_gap
                       and math.hypot(cx[c] - cx[a], cy[c] - cy[a]) <= interp_move)
    return rows


# --------------------------------------------------------------------------- #
# rendering
# --------------------------------------------------------------------------- #

def auto_crop(rows, w, h, aspect, margin=1.0, cover=100.0):
    """Largest window of the requested aspect that stays inside the frames.

    `cover` < 100 lets the worst few frames (usually a knock to the mount) run
    off the sensor rather than shrinking the field of view for the whole movie.
    """
    xs = np.array([r['ax'] for r in rows])
    ys = np.array([r['ay'] for r in rows])
    q = 100.0 - max(0.0, min(100.0, cover))
    hw = float(np.percentile(np.minimum(xs, w - xs), q))
    hh = float(np.percentile(np.minimum(ys, h - ys), q))
    ch = min(2 * hh, 2 * hw / aspect) * margin
    return ch * aspect, ch


def _render_worker(args):
    (src, dst, cx, cy, cw, ch, ow, oh, quality, border) = args
    img = cv2.imread(src, cv2.IMREAD_COLOR)
    if img is None:
        return dst, False
    s = ow / cw
    if s < 0.8:                                   # pre-blur before a big downscale
        sig = 0.4 / s
        img = cv2.GaussianBlur(img, (0, 0), sig)
    M = np.array([[s, 0.0, ow / 2.0 - s * cx],
                  [0.0, s, oh / 2.0 - s * cy]], np.float64)
    out = cv2.warpAffine(img, M, (ow, oh), flags=cv2.INTER_LANCZOS4,
                         borderMode=cv2.BORDER_CONSTANT, borderValue=border)
    ext = os.path.splitext(dst)[1].lower()
    if ext in ('.jpg', '.jpeg'):
        params = [cv2.IMWRITE_JPEG_QUALITY, quality]
    elif ext == '.png':
        params = [cv2.IMWRITE_PNG_COMPRESSION, 3]
    else:
        params = []
    cv2.imwrite(dst, out, params)
    return dst, True


# --------------------------------------------------------------------------- #
# main
# --------------------------------------------------------------------------- #

def parse_size(s):
    m = re.fullmatch(r'\s*(\d+)\s*[xX*]\s*(\d+)\s*', s)
    if not m:
        raise argparse.ArgumentTypeError('expected WxH, e.g. 3840x2160')
    return int(m.group(1)), int(m.group(2))


def main(argv=None):
    ap = argparse.ArgumentParser(
        description='Re-centre an eclipse image sequence and export 16:9 frames.',
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument('-i', '--input', required=True, help='folder of source images')
    ap.add_argument('-o', '--output', help='folder for the aligned frames')
    ap.add_argument('--out-size', type=parse_size, default=(3840, 2160),
                    help='output resolution')
    ap.add_argument('--fov', type=float, default=None,
                    help='frame HEIGHT as a multiple of the solar diameter '
                         '(e.g. 3 = Sun fills a third of the height). '
                         'Default: the widest view that never runs off the sensor.')
    ap.add_argument('--crop', type=parse_size, default=None,
                    help='explicit source-crop window WxH, overrides --fov')
    ap.add_argument('--margin', type=float, default=1.0,
                    help='shrink factor applied to the automatic crop')
    ap.add_argument('--prefix', default='eclipse_', help='output filename prefix')
    ap.add_argument('--ext', default='.jpg', choices=['.jpg', '.png', '.tif'],
                    help='output file type')
    ap.add_argument('--quality', type=int, default=95, help='JPEG quality')
    ap.add_argument('--keep-blank', action='store_true',
                    help='also render frames the camera blanked out')
    ap.add_argument('--smooth', default='auto',
                    help="temporal smoothing of the centre track: 'auto' "
                         "(smooth only where the fit residual says the limb is "
                         "boiling), '0' to lock every frame individually, or an "
                         "odd frame count to force a fixed median window")
    ap.add_argument('--max-rate', type=float, default=40.0,
                    help='px/s above which an isolated centre jump is treated '
                         'as a bad fit')
    ap.add_argument('--totality-margin', type=float, default=90.0,
                    help='seconds either side of totality to re-test against '
                         'the lunar limb')
    ap.add_argument('--radius-tol', type=float, default=0.04,
                    help='fractional limb-radius deviation that rejects a fit')
    ap.add_argument('--step-px', type=float, default=12.0, dest='step_px',
                    help='centre jump (px) between consecutive frames treated '
                         'as the mount being knocked rather than normal drift; '
                         'smoothing never spans one')
    ap.add_argument('--cover', type=float, default=100.0,
                    help='size the automatic crop so this %% of frames are fully '
                         'covered; the rest get black edges')
    ap.add_argument('--detect-only', action='store_true',
                    help='write centres.csv and the report, render nothing')
    ap.add_argument('--centres', help='reuse a previously written centres.csv')
    ap.add_argument('--limit', type=int, default=0, help='only the first N frames')
    ap.add_argument('--every', type=int, default=1, help='use every Nth frame')
    ap.add_argument('--jobs', type=int, default=max(1, (os.cpu_count() or 4) - 1))
    ap.add_argument('--overwrite', action='store_true',
                    help='delete frames from a previous run in the output '
                         'folder before rendering')
    ap.add_argument('--overlay', action='store_true',
                    help='also write check frames with the fitted limb drawn on')
    args = ap.parse_args(argv)

    if str(args.smooth).lower() in ('auto', 'a'):
        args.smooth = 'auto'
    else:
        try:
            args.smooth = int(args.smooth)
        except ValueError:
            raise SystemExit("--smooth must be 'auto', 0, or an odd frame count")

    files = sorted(f for f in os.listdir(args.input)
                   if f.lower().endswith(IMAGE_EXTS))
    if args.every > 1:
        files = files[::args.every]
    if args.limit:
        files = files[:args.limit]
    if not files:
        raise SystemExit(f'No images found in {args.input}')
    print(f'{len(files)} source frames in {args.input}')

    # ---- detect ----------------------------------------------------------- #
    if args.centres and os.path.exists(args.centres):
        print(f'Reusing centres from {args.centres}')
        by_name = {}
        with open(args.centres, newline='') as fh:
            for row in csv.DictReader(fh):
                by_name[row['file']] = row
        rows = []
        for i, f in enumerate(files):
            r = by_name.get(f)
            if r is None:
                rows.append(dict(i=i, file=f, kind='blank', cx=np.nan, cy=np.nan,
                                 r=np.nan, n=0, rms=np.nan, sky=0.0, peak=0.0))
            else:
                rows.append(dict(i=i, file=f, kind=r['kind'],
                                 cx=float(r['cx'] or 'nan'), cy=float(r['cy'] or 'nan'),
                                 r=float(r['r'] or 'nan'), n=int(r['n'] or 0),
                                 rms=float(r['rms'] or 'nan'),
                                 arc=float(r.get('arc') or 0),
                                 flat=float(r.get('flat') or 0),
                                 sky=float(r['sky'] or 0), peak=float(r['peak'] or 0)))
    else:
        tasks = [(i, os.path.join(args.input, f), 4, 20, 'auto')
                 for i, f in enumerate(files)]
        rows = [None] * len(tasks)
        with mp.Pool(args.jobs) as pool:
            for k, d in enumerate(pool.imap_unordered(_detect_worker, tasks,
                                                      chunksize=4), 1):
                rows[d['i']] = d
                if k % 50 == 0 or k == len(tasks):
                    print(f'\r  detecting {k}/{len(tasks)}', end='', flush=True)
        print()

        # Second pass around totality.  Short-exposure frames there show only
        # an arc of inner corona, never a closed ring, so the hole test misses
        # them and the solar-limb method locks onto the wrong edge.  Re-measure
        # a generous window against the lunar limb and keep whichever fit wins.
        #
        # The arbiter is the *solar* fit: with no photosphere showing there is
        # nothing for it to lock onto, so a solar fit that lands on a silly
        # radius is itself the signature of totality.
        for i, r in enumerate(rows):
            r['time'] = frame_time(r['file'], i)
        tot = [i for i, r in enumerate(rows) if r.get('kind') == 'totality']
        if tot:
            lo, hi = min(tot), max(tot)
            t_lo = rows[lo]['time'] - dt.timedelta(seconds=args.totality_margin)
            t_hi = rows[hi]['time'] + dt.timedelta(seconds=args.totality_margin)
            redo = [i for i, r in enumerate(rows)
                    if t_lo <= r['time'] <= t_hi
                    and r.get('kind') not in ('totality', 'blank')]
            solar_r = np.median([r['r'] for r in rows
                                 if r.get('kind') == 'partial'
                                 and r.get('arc', 0) >= 200
                                 and np.isfinite(r.get('r', np.nan))])
            if redo:
                print(f'  totality {rows[lo]["time"]:%H:%M:%S}-'
                      f'{rows[hi]["time"]:%H:%M:%S}; testing {len(redo)} '
                      f'neighbouring frames against the lunar limb')
                rt = [(i, os.path.join(args.input, files[i]), 4, 20, 'ring')
                      for i in redo]
                swapped = 0
                with mp.Pool(min(args.jobs, max(1, len(rt)))) as pool:
                    for d in pool.imap_unordered(_detect_worker, rt, chunksize=2):
                        i = d['i']
                        a = rows[i]
                        if d.get('kind') != 'totality' or not np.isfinite(d.get('r', np.nan)):
                            continue
                        bad_solar = (not np.isfinite(a.get('r', np.nan))
                                     or abs(a['r'] - solar_r) > 0.03 * solar_r
                                     or a.get('rms', 9e9) > 1.5 * (d.get('rms', 0) + 0.3))
                        if bad_solar:
                            d['time'] = a['time']
                            rows[i] = d
                            swapped += 1
                print(f'  {swapped} frames re-measured against the lunar limb')

    for i, r in enumerate(rows):
        r['time'] = frame_time(r['file'], i)

    # Gap handling, totality windowing and smoothing all reason in seconds, read
    # from the Vespera's "<date>_<time>_<seq>" filenames.  Without them the code
    # falls back to one second per frame, which still runs but times the
    # windows wrongly.
    dated = sum(1 for r in rows if TS_RE.search(r['file']))
    if dated < 0.5 * len(rows):
        print(f'  WARNING: only {dated}/{len(rows)} filenames carry a '
              f'timestamp, so frame spacing is being guessed at 1 s/frame. '
              f'Keep the original Vespera filenames for best results.')

    n_flat, fmodel = apply_flattening(rows)
    if fmodel is not None:
        print(f'  refraction model  : flattening {fmodel[1].min()*100:.1f}% -> '
              f'{fmodel[1].max()*100:.1f}%; re-fitted {n_flat} frames with it')

    rows = clean_track(rows, radius_tol=args.radius_tol,
                       max_rate=args.max_rate, smooth=args.smooth,
                       step_px=args.step_px)

    # Every frame has to share one geometry: the crop window is computed once
    # in source pixels and applied to all of them.
    sizes = {(r['w'], r['h']) for r in rows if r.get('w')}
    if len(sizes) > 1:
        listed = ', '.join(f'{w}x{h}' for w, h in sorted(sizes))
        raise SystemExit(
            f'The input folder mixes image sizes ({listed}).\n'
            f'Alignment needs one geometry throughout -- separate the '
            f'resolutions into their own folders and run each on its own.')

    W = next((r['w'] for r in rows if r.get('w')), None)
    H = next((r['h'] for r in rows if r.get('h')), None)
    if W is None:
        probe = cv2.imread(os.path.join(args.input, files[0]))
        H, W = probe.shape[:2]

    # ---- report ----------------------------------------------------------- #
    n_ok = sum(r['ok'] for r in rows)
    n_blank = sum(r['blank'] for r in rows)
    n_tot = sum(r.get('kind') == 'totality' for r in rows)
    solar_r = np.median([r['r'] for r in rows
                         if r['ok'] and r.get('kind') == 'partial'])
    xs = np.array([r['ax'] for r in rows])
    ys = np.array([r['ay'] for r in rows])
    wt = np.array([r.get('smoothw', 0.0) for r in rows])
    print(f'  source frame        : {W} x {H}')
    print(f'  trusted detections  : {n_ok}/{len(rows)}   '
          f'(totality {n_tot}, blank/unusable {n_blank})')
    print(f'  solar radius        : {solar_r:.1f} px  (diameter {2*solar_r:.0f} px)')
    if wt.max() > 0.01:
        print(f'  limb-boil smoothing : applied to {int((wt > 0.01).sum())} frames '
              f'(mean weight {wt[wt > 0.01].mean():.2f}) -- the low-altitude tail')
    print(f'  centre wander       : x {xs.min():.0f}..{xs.max():.0f} '
          f'({xs.max()-xs.min():.0f} px), y {ys.min():.0f}..{ys.max():.0f} '
          f'({ys.max()-ys.min():.0f} px)')

    out_dir = args.output
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    # Check for a previous run's frames *before* writing anything: bailing out
    # after overwriting centres.csv would destroy the measurements this run
    # just spent minutes making.
    if out_dir and not args.detect_only:
        stale = sorted(f for f in os.listdir(out_dir)
                       if f.startswith(args.prefix) and f.endswith(args.ext))
        if stale and not args.overwrite:
            raise SystemExit(
                f'{len(stale)} file(s) matching {args.prefix}*{args.ext} are '
                f'already in {out_dir} ({stale[0]} ... {stale[-1]}).\n'
                f'Leaving them would corrupt the image sequence: any frame '
                f'beyond the ones about to be written would survive and '
                f'Premiere would import it as part of the movie.\n'
                f'Re-run with --overwrite to delete them first, or point '
                f'--output at an empty folder.')
    else:
        stale = []

    csv_path = os.path.join(out_dir or args.input, 'centres.csv')
    with open(csv_path, 'w', newline='') as fh:
        wtr = csv.writer(fh)
        wtr.writerow(['i', 'file', 'time', 'kind', 'ok', 'blank',
                      'usable', 'cx', 'cy', 'r', 'flat', 'arc', 'n', 'rms', 'sky', 'peak',
                      'smoothw', 'ax', 'ay'])
        for r in rows:
            wtr.writerow([r['i'], r['file'], r['time'].isoformat(), r.get('kind'),
                          int(r['ok']), int(r['blank']), int(r['usable']),
                          f"{r.get('cx', float('nan')):.3f}",
                          f"{r.get('cy', float('nan')):.3f}",
                          f"{r.get('r', float('nan')):.3f}",
                          f"{r.get('flat', 0.0):.4f}", f"{r.get('arc', 0.0):.0f}",
                          r.get('n', 0), f"{r.get('rms', float('nan')):.3f}",
                          f"{r.get('sky', 0):.1f}", f"{r.get('peak', 0):.1f}",
                          f"{r.get('smoothw', 0.0):.3f}",
                          f"{r['ax']:.3f}", f"{r['ay']:.3f}"])
    for r in rows:
        r.pop('limb', None)                       # free the sampled limb points
    print(f'  centres written to  : {csv_path}')

    render_rows = [r for r in rows if args.keep_blank or r['usable']]
    if not render_rows:
        raise SystemExit('Every frame was rejected -- nothing to render.')
    dropped = len(rows) - len(render_rows)
    if dropped:
        print(f'  dropping            : {dropped} frame(s) with no usable '
              f'position (blank exposures / mount knocked mid-gap)')

    # ---- framing ---------------------------------------------------------- #
    ow, oh = args.out_size
    aspect = ow / oh
    if args.crop:
        cw, ch = args.crop
    elif args.fov:
        ch = args.fov * 2 * solar_r
        cw = ch * aspect
    else:
        cw, ch = auto_crop(render_rows, W, H, aspect, args.margin, args.cover)
    cw, ch = float(cw), float(ch)
    xs = np.array([r['ax'] for r in render_rows])
    ys = np.array([r['ay'] for r in render_rows])
    slack = np.minimum(np.minimum(xs, W - xs) - cw / 2,
                       np.minimum(ys, H - ys) - ch / 2)
    n_over = int((slack < -0.5).sum())
    print(f'  crop window         : {cw:.0f} x {ch:.0f} px  '
          f'-> output {ow} x {oh}  (scale {ow/cw:.3f}x)')
    print(f'  Sun fills           : {2*solar_r/ch*100:.0f}% of frame height')
    if n_over:
        worst = render_rows[int(np.argmin(slack))]
        print(f'  NOTE: {n_over} frame(s) run off the sensor by up to '
              f'{-slack.min():.0f} px and will have black edges '
              f'(worst: {worst["file"]}). Use --margin <1, a smaller --fov, '
              f'or --cover to trade this off.')
    elif args.cover >= 100.0:
        tight = render_rows[int(np.argmin(slack))]
        print(f'  field of view limited by {tight["file"]} '
              f'({slack.min():.0f} px of slack)')

    if args.detect_only or not out_dir:
        if not out_dir:
            print('No --output given; stopping after detection.')
        return 0

    for f in stale:                      # --overwrite was given; checked above
        os.remove(os.path.join(out_dir, f))
    if stale:
        print(f'  cleared             : {len(stale)} frame(s) from a previous run')

    # ---- render ----------------------------------------------------------- #
    tasks = []
    manifest = []
    for k, r in enumerate(render_rows, 1):
        dst = os.path.join(out_dir, f'{args.prefix}{k:05d}{args.ext}')
        tasks.append((os.path.join(args.input, r['file']), dst,
                      r['ax'], r['ay'], cw, ch, ow, oh, args.quality, (0, 0, 0)))
        manifest.append((k, os.path.basename(dst), r['file'],
                         r['time'].isoformat(), r.get('kind'), int(r['ok'])))

    done = 0
    with mp.Pool(args.jobs) as pool:
        for _dst, good in pool.imap_unordered(_render_worker, tasks, chunksize=4):
            done += 1
            if done % 25 == 0 or done == len(tasks):
                print(f'\r  rendering {done}/{len(tasks)}', end='', flush=True)
    print()

    with open(os.path.join(out_dir, 'manifest.csv'), 'w', newline='') as fh:
        wtr = csv.writer(fh)
        wtr.writerow(['out_index', 'out_file', 'source_file', 'time', 'kind',
                      'detected'])
        wtr.writerows(manifest)

    if args.overlay:
        ov_dir = os.path.join(out_dir, 'overlay')
        os.makedirs(ov_dir, exist_ok=True)
        step = max(1, len(render_rows) // 40)
        for r in render_rows[::step]:
            img = cv2.imread(os.path.join(args.input, r['file']))
            c = (0, 255, 0) if r['ok'] else (0, 128, 255)
            if np.isfinite(r.get('r', np.nan)):
                cv2.circle(img, (int(round(r['cx'])), int(round(r['cy']))),
                           int(round(r['r'])), c, 3)
            cv2.drawMarker(img, (int(round(r['ax'])), int(round(r['ay']))),
                           (0, 0, 255), cv2.MARKER_CROSS, 80, 3)
            cv2.putText(img, f"{r['file']} {r.get('kind')} r={r.get('r', 0):.1f}",
                        (30, 60), cv2.FONT_HERSHEY_SIMPLEX, 1.2, (255, 255, 255), 2)
            cv2.imwrite(os.path.join(ov_dir, 'chk_' + r['file'] + '.jpg'),
                        cv2.resize(img, (W // 2, H // 2)),
                        [cv2.IMWRITE_JPEG_QUALITY, 85])
        print(f'  overlay checks      : {ov_dir}')

    print(f'\nDone. {len(tasks)} frames in {out_dir}')
    print(f'In Premiere: File > Import, pick {args.prefix}00001{args.ext}, '
          f'tick "Image Sequence".')
    return 0


if __name__ == '__main__':
    sys.exit(main())
