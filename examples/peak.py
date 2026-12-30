"""Windowed Fourier peak localization on native CT blocks in ZYX."""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from numba import njit
from scipy import fft
from scipy import ndimage as ndi


@lru_cache(maxsize=8)
def window(n):
    t = np.sin(np.linspace(0.0, np.pi, n, dtype="f"))
    t = np.minimum(t * 1.8, 1.0) ** 2
    return t[:, None, None] * t[None, :, None] * t[None, None]


def high(q, sigma=1.35):
    # Suppress mask boundaries, slowly varying attenuation and bright mineral.
    v = q.astype("f")
    z = v > 0
    ref = float(v.mean()) if z.all() else (float(v[z].mean()) if z.any() else 90.0)
    v[~z] = ref
    v = v.clip(max(1.0, ref - 65.0), ref + 65.0)
    if sigma > 0.0:
        v -= ndi.gaussian_filter(v, sigma, mode="reflect")
    if not z.all():
        v *= ndi.minimum_filter(z, 3)
    v *= window(len(v))
    return v


@lru_cache(maxsize=12)
def freq(n, band):
    i = fft.fftfreq(n).astype("f")
    x, y, z = np.meshgrid(i, i, fft.rfftfreq(n).astype("f"), indexing="ij")
    t = np.sqrt(x * x + y * y + z * z)
    use = (t > 1.4 / n) & (t < band)
    w = np.stack((x[use], y[use], z[use]), axis=-1) * np.float32(2 * np.pi)
    factor = np.where(z[use] == 0.0, 1.0, 2.0).astype("f")
    factor *= np.minimum(1.0, (band - t[use]) / 0.08)
    return use, w, factor


def complexpair(a, b, sigma=1.35):
    aa = fft.rfftn(high(a, sigma))
    bb = fft.rfftn(high(b, sigma))
    return aa, bb


def coarse(a, b, radii=(18, 5, 5)):
    aa, bb = complexpair(a, b, 1.8)
    m = aa.conj() * bb
    f = np.abs(m)
    m /= np.sqrt(np.maximum(f.mean() * 0.055, f))
    v = fft.irfftn(m, s=a.shape)
    sel = [np.arange(-r, r + 1) for r in radii]
    cube = v[np.ix_(*sel)]
    best = np.asarray(np.unravel_index(cube.argmax(), cube.shape)) - np.asarray(radii)
    return best, float(cube.max() / max(1.0e-9, cube.std()))


@njit(cache=True)
def system(q, c, k):
    cov = np.zeros((3, 3), np.float64)
    rhs = np.zeros(3, np.float64)
    total = 0.0
    for j in range(len(c)):
        d = k[j, 0] * q[0] + k[j, 1] * q[1] + k[j, 2] * q[2]
        cs = math.cos(d)
        sn = math.sin(d)
        z = c[j].real * cs - c[j].imag * sn
        a = -c[j].imag * cs - c[j].real * sn
        total += z
        for x in range(3):
            rhs[x] += k[j, x] * a
            for y in range(x + 1):
                cov[x, y] += z * k[j, x] * k[j, y]
    for x in range(3):
        for y in range(x):
            cov[y, x] = cov[x, y]
    return total, rhs, cov


def fine(a, b, band=0.375, sigma=1.35):
    aa, bb = complexpair(a, b, sigma)
    keep, k, factor = freq(len(a), band)
    left = aa[keep]
    right = bb[keep]
    cross = left.conj() * right * factor
    norm = math.sqrt(
        float(np.sum(np.abs(left) ** 2 * factor)) * float(np.sum(np.abs(right) ** 2 * factor))
    )
    q = np.zeros(3)
    z = cov = None
    for i in range(6):
        z, r, cov = system(q, cross, k)
        ev = np.linalg.eigvalsh(cov)
        if norm < 1.0e-3:
            return q, 0.0, 0.0
        if ev[0] < 0.0:
            cov += np.eye(3) * (abs(ev[0]) + 0.02 * norm)
        jump = np.linalg.solve(cov + np.eye(3) * 1.0e-6 * norm, r)
        if np.linalg.norm(jump) < 0.0001 or i == 5:
            break
        q += jump / max(1.0, np.linalg.norm(jump) / 0.55)
        if np.linalg.norm(q) > 1.8:
            return q, 0.0, 0.0
    return q, float(z / norm), float(ev[0] / norm)


def match(a, b, guess=None, radii=(18, 5, 5), width=None, band=0.375, sigma=1.35):
    n = len(a)
    if a.shape != b.shape or a.shape != (n,) * 3:
        raise ValueError("Cubic blocks")
    # Integer alignment first, then compare fits within the common footprint.
    if guess is None:
        off, height = coarse(a, b, radii)
    else:
        off = np.rint(guess).astype(int)
        height = -1.0
    w = width or min(48, n - int(np.max(np.abs(off)))) // 4 * 4
    start = (n - w - off) // 2
    if w < 24 or (start < 0).any() or (start + off < 0).any():
        raise ValueError(("No common footprint", start, w, off))
    ca = a[tuple(slice(s, s + w) for s in start)]
    cb = b[tuple(slice(s, s + w) for s in start + off)]
    if ca.shape != (w, w, w) or cb.shape != ca.shape:
        raise ValueError("Missing overlap")
    delta, corr, stable = fine(ca, cb, band, sigma)
    return {
        "offset": (off + delta).tolist(),
        "coarse": off.tolist(),
        "score": corr,
        "min_curve": stable,
        "height": height,
        "center": (start + 0.5 * (w - 1)).tolist(),
        "sites": int(np.count_nonzero(ca)),
        "size": w,
    }
