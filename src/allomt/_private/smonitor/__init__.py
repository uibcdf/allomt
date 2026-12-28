"""Load optional diagnostics only on recorder failure."""

import warnings
from pathlib import Path

from .catalog import CATALOG, CODES
from .meta import META

PACKAGE_ROOT = Path(__file__).resolve().parents[2]


def warn_recording_failure(operation, exception_type):
    """Keep provider error text and user data out of warnings and saved records."""
    code = CATALOG["warnings"]["CitationWarning"]["code"]
    facts = {"operation": operation, "exception_type": exception_type}
    try:
        from smonitor.integrations import DiagnosticBundle, register_provider
        from smonitor.integrations.diagnostic import CatalogWarning

        class CitationWarning(CatalogWarning):
            catalog_key = "CitationWarning"

        register_provider(PACKAGE_ROOT, provider="allomt")
        bundle = DiagnosticBundle(CATALOG, META, PACKAGE_ROOT, bootstrap_policy=False)
        bundle.warn(
            CitationWarning(catalog=CATALOG, meta=META, extra=facts), caller=operation
        )
    except Warning:
        raise
    except Exception as error:
        message = CODES[code]["user_message"].format(**facts)
        warnings.warn(
            f"{code} {message} SMonitor unavailable ({type(error).__name__}).",
            RuntimeWarning,
            stacklevel=3,
        )
    return {"code": code, **facts}
