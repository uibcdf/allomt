"""Read Figures 1C and 8A from the pinned Gordon et al. pre-proof."""

from collections import defaultdict
from hashlib import sha256
from statistics import mean

from _mbp_probe_panels import _centres, _pixels


def _points(pixels, width, rgb, box):
    """Read exact-colour cores, excluding anti-aliased edges and adjacent colours."""
    target = bytes(rgb)
    left, right, top, bottom = box
    for y in range(top, bottom):
        start = 3 * y * width
        end = start + 3 * right
        pos = pixels.find(target, start + 3 * left, end)
        while pos >= 0:
            if pos % 3 == 0:
                yield (pos - start) // 3, y
            pos = pixels.find(target, pos + 1, end)


def _gold_traces(points, panel):
    # The resting trace is interrupted by other curves. Individual active
    # dashes are much smaller. Skip the intersection of the two gold traces.
    remaining = set(points)
    solid = defaultdict(list)
    dashed = []
    low, high = panel["dash_area"]
    start, stop = panel["crossing"]
    while remaining:
        cluster = [remaining.pop()]
        for x, y in cluster:
            for i in range(x - 1, x + 2):
                for j in range(y - 1, y + 2):
                    if (i, j) in remaining:
                        remaining.remove((i, j))
                        cluster.append((i, j))
        if len(cluster) >= panel["solid_area"]:
            for x, y in cluster:
                if (x < start or x >= stop) and x % panel["solid_stride"] == 0:
                    solid[x].append(y)
        elif low <= len(cluster) <= high:
            x, y = (round(mean(axis), 4) for axis in zip(*cluster, strict=True))
            if x < start or x >= stop:
                dashed.append([x, y])
    resting = [[x, (min(ys) + max(ys)) / 2] for x, ys in sorted(solid.items())]
    return [resting, sorted(dashed)]


def _ticks(pixels, panel):
    width = panel["pixels"][0]
    x0, x1, y = panel["x_scan"]
    y0, y1, x = panel["y_scan"]
    return {
        "x": _centres(pixels, width, (y, y + 1), (x0, x1), 64, 1, vertical=True),
        "y": _centres(pixels, width, (y0, y1), (x, x + 1), 64, 1),
    }


def _disk(points):
    xs, ys = zip(*points, strict=True)
    if not all(55 <= max(axis) - min(axis) <= 65 for axis in (xs, ys)):
        raise ValueError("unexpected Figure 8A marker")
    return [(min(axis) + max(axis)) / 2 for axis in (xs, ys)]


def read(path, plan):
    """Extract only the recorded panels after verifying the article identity."""
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != plan["paper"]["sha256"]:
        raise ValueError("unexpected Gordon PDF")
    labels = plan["paper"]["chemistries"]
    density, transfer = plan["density"], plan["efficiency"]
    pixels = _pixels(raw, density)
    axes = _ticks(pixels, density)
    traces = _gold_traces(
        _points(pixels, density["pixels"][0], labels["Ru"]["rgb"], density["box"]),
        density,
    )
    del pixels
    pixels = _pixels(raw, transfer)
    return {
        "pdf_sha256": plan["paper"]["sha256"],
        "1C": axes | {"Ru": traces},
        "8A": _ticks(pixels, transfer)
        | {
            name: [
                _disk(_points(pixels, transfer["pixels"][0], label["rgb"], box))
                for box in transfer["boxes"]
            ]
            for name, label in labels.items()
        },
    }
