"""Read pinned MBP figure streams and verify the plotted distance measurements."""

import re
import zlib
from hashlib import sha256


def _centres(pixels, width, rows, columns, threshold, length, *, vertical=False):
    """Find unbroken dark strokes in one recorded strip."""
    scan, (start, end) = (columns, rows) if vertical else (rows, columns)
    spans = []
    dark = bytes(int(i < threshold) for i in range(256))
    stroke = b"\x01" * (3 * length)
    for y in range(*scan):
        if vertical:
            line = b"".join(
                pixels[i : i + 3]
                for i in range(
                    3 * (start * width + y), 3 * (end * width + y), 3 * width
                )
            )
        else:
            line = pixels[3 * (y * width + start) : 3 * (y * width + end)]
        # Match complete RGB triplets so a bright red symbol is never a tick.
        band = line.translate(dark)
        offset = band.find(stroke)
        while offset >= 0 and offset % 3:
            offset = band.find(stroke, offset + 1)
        if offset < 0:
            continue
        if not spans or y != spans[-1][1] + 1:
            spans.append([y, y])
        spans[-1][1] = y
    return [(a + b) / 2 for a, b in spans]


def _pixels(raw, panel):
    # The caller checks the exact PDF hash before using fixed object numbers.
    width, height = panel["pixels"]
    header = rb"\b%d 0 obj\s*<<(.*?)>>\s*stream\r?\n" % panel["object"]
    match = re.search(header, raw, re.DOTALL)
    if not match:
        raise ValueError("missing panel")
    size = int(re.search(rb"/Length (\d+)", match[1])[1])
    pixels = zlib.decompress(raw[match.end() : match.end() + size])
    if len(pixels) != 3 * width * height:
        raise ValueError("wrong panel dimensions")
    return pixels


def _locate(raw, panel, threshold, horizontal=None):
    width = panel["pixels"][0]
    pixels = _pixels(raw, panel)
    ticks = _centres(pixels, width, panel["rows"], panel["ticks"], threshold, 20)
    markers = []
    for columns in panel["markers"]:
        centres = _centres(pixels, width, panel["rows"], columns, threshold, 60)
        if len(centres) != 1:
            raise ValueError("missing or ambiguous average marker")
        markers.append(centres[0])
    if horizontal is not None:
        x = horizontal["tick_x"]
        columns = (int(x[0]) - 12, int(x[-1]) + 12)
        xticks = _centres(
            pixels,
            width,
            horizontal["tick_rows"],
            columns,
            threshold,
            12,
            vertical=True,
        )
        means = []
        for columns, y in zip(panel["markers"], markers, strict=True):
            rows = (int(y) - 38, int(y) + 39)
            xs = _centres(pixels, width, rows, columns, threshold, 60, vertical=True)
            if len(xs) != 1:
                raise ValueError("missing or ambiguous mean distance")
            means.append(xs[0])
        if xticks != x or means != horizontal["mean_x"]:
            raise ValueError(
                f"changed horizontal scale or mean position {xticks}, {means}"
            )
    return ticks, markers


def verify(path, readings, *, horizontal=None):
    """Only the pinned article layout is supported. Never render or execute a PDF."""
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != readings["pdf_sha256"]:
        raise ValueError("unexpected article PDF")
    for name, panel in readings["panels"].items():
        x = None if horizontal is None else horizontal[name]
        ticks, markers = _locate(raw, panel, readings["threshold"], x)
        if ticks != panel["tick_y"] or markers != panel["mean_y"]:
            raise ValueError("changed axis or mean position")
