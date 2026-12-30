"""Compare the same published surface on two reconstructions at native CT pitch.

Input meshes come from examples/demo.py. Only range-pinned compressed blocks
are read from the public volume. There is no ink inference.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from papyrus_pair import transform
from papyrus_pair.io import load_mesh

if __package__:
    from . import refit
else:
    import refit

DEPTHS = (-4, -2, 0, 2, 4)
HOME = Path(__file__).resolve().parents[1] / "docs" / "surfaces"
SCANS = ("0211", "1203", "1447")


def grid(scan, folder):
    raw = refit.read(scan)
    m = raw["model"]
    f = folder / scan / "input.tifxyz"
    index = json.loads(Path(__file__).with_name("meshes.json").read_text(encoding="utf8"))[scan]
    if m["source"] != index["original"] or m["target"] != index["december"]:
        raise ValueError("Wrong pairing")
    for name, digest in index["sha256"].items():
        if hashlib.sha256((f / name).read_bytes()).hexdigest() != digest:
            raise OSError("Source mesh changed")
    xyz, meta = load_mesh(f)
    other, _ = load_mesh(folder / scan / "paired.tifxyz")
    mask = xyz[..., 0] >= 0.0
    if not np.allclose(meta["scale"], [0.05, 0.05]) or not np.array_equal(
        mask, other[..., 0] >= 0.0
    ):
        raise ValueError("Incompatible grid")
    p = xyz[mask].astype("d")
    if not np.array_equal(transform(p, m["source"], m["target"]).astype("f"), other[mask]):
        raise ValueError("Wrong destination surface")
    baseline = xyz.copy()
    baseline[mask] = p + refit.community(p[:, ::-1], raw)[:, ::-1]
    depth = ndi.distance_transform_cdt(np.pad(mask, 1), metric="chessboard")[1:-1, 1:-1]
    y, x = np.unravel_index(depth.argmax(), depth.shape)
    radius = min(16, int(depth[y, x]) - 4)
    if radius < 8:
        raise ValueError("Insufficient room on test surface")
    r = radius * 20
    indices = (
        np.indices((r * 2, r * 2), dtype="f") / 20.0
        + np.asarray([y - radius, x - radius], "f")[:, None, None]
    )

    def sample(pos):
        a = pos[y - radius - 3 : y + radius + 4, x - radius - 3 : x + radius + 4]
        if (a < 0.0).any():
            raise ValueError("Hole")
        grid = indices - np.array([y - radius - 3, x - radius - 3], "f")[:, None, None]
        pt = np.stack(
            [
                ndi.map_coordinates(ch, grid, order=3, mode="mirror", output="f")
                for ch in np.moveaxis(a, 2, 0)
            ],
            -1,
        )
        dy, dx = np.gradient(pt, axis=(0, 1))
        norm = np.cross(dx, dy)
        sz = np.linalg.norm(norm, axis=-1)
        if sz.min() < 0.001:
            raise ValueError("Singular input")
        norm /= sz[..., None]
        center = pt[r, r].round().astype(int)
        return pt, norm, center

    stack = list(map(sample, [xyz, baseline, other]))
    # Both target overlays are shown at the same physical XY slice.
    stack[1] = (stack[1][0], stack[1][1], stack[2][2])
    return (
        raw,
        stack,
        {
            "center_vu": [int(y), int(x)],
            "radius_guides": radius,
            "pixels": (2 * r) ** 2,
            "centers_xyz": [a[2].tolist() for a in stack],
            "pitch": m["um"],
            "depths": list(DEPTHS),
        },
    )


def inputs(sheet):
    pts, norm, center = sheet
    for k in DEPTHS:
        yield str(k), pts + float(k) * norm
    y, x = np.indices((256, 384), dtype="f")
    xyz = np.stack([x - 192, y - 128, np.zeros_like(x)], axis=2) + center.astype("f")
    yield "xy", xyz


def codes(xyz):
    x, y, z = np.moveaxis(xyz.astype(np.int32), -1, 0)
    if min(x.min(), y.min(), z.min()) < 0:
        raise ValueError("Negative index")
    return ((z // 64) * 1024 + y // 64) * 1024 + x // 64


def needed(sheets):
    found = set()
    for sheet in sheets:
        for k, points in inputs(sheet):
            a = np.floor(points).astype(np.int32)
            # Most points and all their interpolation neighbors are in one block.
            edge = a[np.any(a % 64 == 63, axis=2)]
            found.update(np.unique(codes(a)).tolist())
            if len(edge):
                for d in np.ndindex(2, 2, 2):
                    found.update(np.unique(codes(edge + np.array(d, "i"))).tolist())
    return [[k // 1048576, k // 1024 % 1024, k % 1024] for k in sorted(found)]


def fetch_stack(sheets, loader, addresses):
    keys = [r[0] for r in addresses]
    index = np.asarray(keys, dtype="i")
    keys1 = codes(index[:, ::-1] * 64)
    if (np.diff(keys1) <= 0).any() or len(keys) > 2500:
        raise ValueError("Bad sampling index")
    data = np.empty((len(keys), 64**3), np.uint8)
    for i, r in enumerate(addresses):
        data[i] = loader(r).reshape(-1)

    def interp(xyz):
        base = np.floor(xyz).astype(np.int32)
        u = xyz - base.astype("f")
        out = np.zeros(xyz.shape[:2], "f")
        for d in np.ndindex(2, 2, 2):
            ix = base + np.array(d, "i")
            c = codes(ix)
            p = np.searchsorted(keys1, c)
            if not np.all(keys1[p] == c):
                raise ValueError("Incomplete sampling index")
            x, y, z = np.moveaxis(ix % 64, 2, 0)
            weight = np.where(np.array(d), u, 1 - u).prod(-1)
            out += weight * data[p, (z * 64 + y) * 64 + x]
        return out

    return [{k: interp(points) for k, points in inputs(s)} for s in sheets]


def highpass(a):
    return ndi.gaussian_filter(a, 0.65) - ndi.gaussian_filter(a, 3.0)


def per_depth(planes):
    def correlation(x, y):
        return float(np.corrcoef(x.ravel(), y.ravel())[0, 1])

    stack = np.stack([[group[str(k)] for k in DEPTHS] for group in planes])
    high = np.stack([[highpass(a) for a in group] for group in stack])
    details = {}
    for i, name in [(1, "affine"), (2, "pair")]:
        signal = high[0]
        tested = high[i]
        details[name] = {
            "raw": correlation(stack[0], stack[i]),
            "highpass": correlation(signal, tested),
            "depth_highpass": [correlation(a, b) for a, b in zip(signal, tested)],
            "raw_mae": float(np.mean(abs(stack[0] - stack[i]), dtype="d")),
            "highpass_mae": float(np.mean(abs(signal - tested), dtype="d")),
        }
    return details, high


def contour(sheet):
    # Endpoints of the triangle / XY intersections in image coordinates.
    xyz, _, c = sheet
    h = xyz[..., 2] - c[2]
    out = []
    for b in ((0, 1), (1, 0)):
        a0 = h[:-1, :-1]
        a1 = h[b[0] : b[0] + h.shape[0] - 1, b[1] : b[1] + h.shape[1] - 1]
        a2 = h[1:, 1:]
        sides = (a0 >= 0).astype("i") + (a1 >= 0) + (a2 >= 0)
        y, x = np.where((sides == 1) | (sides == 2))
        triangles = np.stack([xyz[y, x], xyz[y + b[0], x + b[1]], xyz[y + 1, x + 1]], 1)
        heights = triangles[..., 2] - c[2]
        signs = heights >= 0
        i, j = np.nonzero(signs != np.roll(signs, -1, axis=1))
        k = (j + 1) % 3
        t = heights[i, j] / (heights[i, j] - heights[i, k])
        pts = (1.0 - t[:, None]) * triangles[i, j, :2] + t[:, None] * triangles[i, k, :2]
        out.append(pts.reshape(-1, 2, 2) - c[:2] + [192, 128])
    return np.concatenate(out)


def show(scan, stack, frames, meta, out):
    from PIL import Image, ImageDraw, ImageFont

    result, high = per_depth(frames)
    xy = np.stack([a["xy"] for a in frames])

    # Exactly one display scale per row across all three columns.
    def limits(a):
        lo, hi = np.percentile(a, [0.8, 99.2])
        return float(lo), float(hi)

    def gray(x, scale, width, height):
        low, hi = scale
        u = np.clip(255 * (x - low) / max(hi - low, 0.01), 0.0, 255.0)
        return (
            Image.fromarray(u.astype("uint8"))
            .convert("RGB")
            .resize((width, height), Image.Resampling.LANCZOS)
        )

    def text_at(d, x, y, txt, sz=22, col="#143634"):
        d.text((x, y), txt, font=ImageFont.load_default(size=sz), fill=col)

    ref = limits(xy)
    fiber = limits(high[:, 2])
    img = Image.new("RGB", (1624, 1192), "#fffefa")
    dr = ImageDraw.Draw(img)
    text_at(dr, 32, 20, f"PHerc. {scan}    /    Same surface, two reconstructions", 36)
    side = round(np.sqrt(meta["pixels"]))
    text_at(
        dr,
        32,
        74,
        f"Center plane    /    {side} pixels per side at nominal {meta['pitch']:.3f} micron spacing. Each row uses one shared contrast scale.",
        22,
    )
    annot = []
    for i, name in enumerate(
        ["Published grid on original CT", "Affine on December CT", "Papyrus Pair on December CT"]
    ):
        left = 32 + i * 524
        text_at(dr, left, 122, name, 25)
        img.paste(gray(high[i, 2], fiber, 512, 512), (left, 168))
        c = stack[i][2]
        lines = contour(stack[i])
        panel = gray(xy[i], ref, 1024, 682)
        ink = ImageDraw.Draw(panel)
        for p, q in (lines + 0.5) * (1024.0 / 384) - 0.5:
            ink.line([tuple(p), tuple(q)], fill="#ff9b36", width=4)
        img.paste(panel.resize((512, 341), Image.Resampling.LANCZOS), (left, 739))
        text_at(dr, left, 696, f"XY   /   Z {c[2]}   /   Center ({c[0]}, {c[1]})", 21)
        if i == 0:
            foot = "Five sampled depths   /   -4, -2, 0, +2, +4"
        else:
            m = result["affine" if i == 1 else "pair"]
            foot = f"Detail correlation   {m['highpass']:.4f}     CT   {m['raw']:.4f}"
        text_at(dr, left, 1096, foot, 22, "#006d63")
        keep = np.all((lines >= 0.0) & (lines < [384, 256]), axis=(1, 2))
        length = np.linalg.norm(np.diff(lines[keep], axis=1), axis=2).sum()
        if length < 15.0:
            raise ValueError("No visible surface crossing")
        annot.append(float(length))
    text_at(
        dr,
        32,
        1154,
        "The orange line marks the grid intersection. Similarity does not establish winding identity. Vesuvius Challenge CT, CC BY-NC 4.0. Affine by campbelltron1.",
        19,
    )
    out.mkdir(parents=True, exist_ok=True)
    img.save(out / (scan + ".png"))
    return {"scan": scan, "metrics": result, "selection": meta, "visible_contour": annot}


def main():
    import requests

    if __package__:
        from . import replay
    else:
        import replay
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("meshes", type=Path, help="Output of examples/demo.py")
    p.add_argument("cache", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--scan", choices=(*SCANS, "all"), default="0211")
    args = p.parse_args()
    if args.output.exists():
        raise FileExistsError("Use a new output directory")
    with requests.Session() as session:
        for scan in SCANS if args.scan == "all" else [args.scan]:
            raw, stack, meta = grid(scan, args.meshes)
            info = json.loads((HOME / (scan + ".json")).read_text(encoding="utf8"))
            if info["selection"] != meta or info["scan"] != scan:
                raise ValueError("Wrong region")
            data = []
            for i, sheets in enumerate((stack[:1], stack[1:])):
                prefix = raw["sources"]["0"][i]

                def loader(r, prefix=prefix):
                    return replay.block(session, prefix, r, args.cache, args.fetch)

                data.extend(fetch_stack(sheets, loader, info["blocks"][i]))
            result = show(scan, stack, data, meta, args.output)
            reference = json.loads((HOME / "summary.json").read_text(encoding="utf8"))[scan]
            for key in ("affine", "pair"):
                for field, x in result["metrics"][key].items():
                    if not np.allclose(x, reference["metrics"][key][field], atol=2.0e-5, rtol=0.0):
                        raise ValueError(f"Changed result {scan} {key} {field}")
            (args.output / (scan + "-scores.json")).write_text(
                json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8"
            )
            print(scan, "verified", result["metrics"])


if __name__ == "__main__":
    main()
