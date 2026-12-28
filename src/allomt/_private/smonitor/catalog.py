"""AlloMT diagnostics for optional recording failures."""

CODES = {
    "ALLOMT-W001": {
        "title": "Incomplete citation recording",
        "user_message": "Ackredit recording failed for {operation} ({exception_type}). "
        "The calculation completed and retains its offline references.",
        "user_hint": "Check the Ackredit environment before recording another calculation.",
    }
}
CATALOG = {
    "warnings": {
        "CitationWarning": {
            "code": "ALLOMT-W001",
            "level": "WARNING",
            "source": "allomt.attribution",
        }
    }
}
SIGNALS = {}
