"""Record method credit after successful calculations in the caller's session."""

from contextlib import contextmanager
from contextvars import ContextVar
from copy import deepcopy
from dataclasses import dataclass, field
from functools import cache
from sys import modules

_ENABLED = ContextVar("allomt_attribution", default=False)


@dataclass(frozen=True, kw_only=True)
class CitedResult:
    """Keep citations independent of the numerical value and positional API."""

    attribution: dict = field(default_factory=dict, compare=False, repr=False)


@contextmanager
def attribution():
    """Contribute completed AlloMT methods to the current Ackredit session.

    Offline references are retained even outside this context. Activating it
    does not start a session or enable hooks, reminders or online enrichment.
    """
    token = _ENABLED.set(True)
    try:
        yield
    finally:
        _ENABLED.reset(token)


@cache
def _distribution_version():
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version("allomt")
    except PackageNotFoundError:
        return None


def _load_provider():
    try:
        from depdigest import is_installed
    except ModuleNotFoundError as exc:
        # The standalone profile lacks both the recorder and its dependencies.
        from importlib.util import find_spec

        if exc.name == "depdigest" and find_spec("ackredit") is None:
            return None
        raise

    if not is_installed("ackredit"):
        return None
    import ackredit

    return ackredit


def _capture(provider, payload):
    operation = payload["operation"]
    context = {key: payload[key] for key in ("producer", "version", "version_source")}
    context["ackredit_version"] = provider.__version__
    with provider.capture(operation, context=context) as run:
        with provider.scope(operation):
            for item, use in zip(payload["references"], payload["uses"], strict=True):
                provider.register_item(**deepcopy(item))
                provider.track_item(**deepcopy(use))
    return run.attribution.to_dict()


def record(
    operation,
    *criteria,
    sources=(),
    graph_backend=None,
    array_backend=None,
    gnm_type=None,
):
    """Build a detached record and isolate only the optional recorder boundary."""
    operation = f"allomt.{operation}"
    references = []
    uses = []

    def add(item, role, **context):
        references.append(deepcopy(item))
        uses.append({"item_id": item["id"], "roles": [role], "context": context})

    for work, criterion in criteria:
        add(work, "scientific_criterion", criterion=criterion)
    for work in sources:
        add(work, "data_source")

    def software(module, title, url):
        version = module.__version__
        add(
            {
                "id": f"software:{module.__name__}:{version}",
                "type": "software",
                "title": title,
                "url": url,
                "version": version,
            },
            "executed_software",
            software=title,
            version=version,
        )

    if graph_backend is not None and graph_backend is modules.get("networkx"):
        software(graph_backend, "NetworkX", "https://networkx.org")
    if array_backend is not None and array_backend is modules.get("numpy"):
        software(array_backend, "NumPy", "https://numpy.org")
    enm = modules.get("elastnetmt")
    if gnm_type is not None and gnm_type is getattr(enm, "GaussianNetworkModel", None):
        software(enm, "ElastNetMT", "https://github.com/uibcdf/elastnetmt")
    payload = {
        "producer": "AlloMT",
        "version": _distribution_version(),
        "version_source": "distribution_metadata",
        "operation": operation,
        "references": references,
        "uses": uses,
        "status": "offline",
    }
    if _ENABLED.get():
        try:
            provider = _load_provider()
            if provider is None:
                payload["status"] = "unavailable"
            else:
                payload["ackredit"] = _capture(provider, payload)
                payload["status"] = "recorded"
        except Exception as error:
            from ._private.smonitor import warn_recording_failure

            payload["status"] = "failed"
            payload["diagnostic"] = warn_recording_failure(
                operation, type(error).__name__
            )
    return payload
