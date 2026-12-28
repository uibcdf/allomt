"""Checks for ordered scientific inputs."""

from collections.abc import Mapping, Set


def _sequence(values, label):
    if isinstance(values, (str, bytes, Set, Mapping)):
        raise TypeError(f"supply ordered {label}")
    return tuple(values)
