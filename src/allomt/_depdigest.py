"""Optional recording tools. Native calculations require none of them."""

LIBRARIES = {
    name: {"type": "soft", "pypi": None, "conda": name, "channel": "uibcdf"}
    for name in ("ackredit", "smonitor", "depdigest")
}
