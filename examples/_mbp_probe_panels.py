"""Verify the four width readings against the two identified PDF image streams."""

import re
import zlib
from hashlib import sha256


def _centres(pixels, width, rows, columns, threshold, length):
    """Find unbroken dark horizontal strokes in one recorded strip."""
    x0, x1 = columns
    spans = []
    dark = bytes(int(i < threshold) for i in range(256))
    stroke = b"\x01" * (3 * length)
    for y in range(*rows):
        start = 3 * (y * width + x0)
        line = pixels[start : start + 3 * (x1 - x0)]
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


def _locate(raw, panel, threshold):
    # The exact PDF hash protects these two fixed object numbers and layouts.
    width, height = panel["pixels"]
    header = rb"\b%d 0 obj\s*<<(.*?)>>\s*stream\r?\n" % panel["object"]
    match = re.search(header, raw, re.DOTALL)
    if not match:
        raise ValueError("missing panel")
    size = int(re.search(rb"/Length (\d+)", match[1])[1])
    pixels = zlib.decompress(raw[match.end() : match.end() + size])
    if len(pixels) != 3 * width * height:
        raise ValueError("wrong panel dimensions")
    ticks = _centres(pixels, width, panel["rows"], panel["ticks"], threshold, 20)
    markers = []
    for columns in panel["markers"]:
        centres = _centres(pixels, width, panel["rows"], columns, threshold, 60)
        if len(centres) != 1:
            raise ValueError("missing or ambiguous average marker")
        markers.append(centres[0])
    return ticks, markers


def verify(path, readings):
    """Only the pinned article layout is supported. Never render or execute a PDF."""
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != readings["pdf_sha256"]:
        raise ValueError("unexpected article PDF")
    for panel in readings["panels"].values():
        ticks, markers = _locate(raw, panel, readings["threshold"])
        if ticks != panel["tick_y"] or markers != panel["mean_y"]:
            raise ValueError("changed axis or mean position")
