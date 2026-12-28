"""Scientific credit is earned on execution and stays with each result."""

import json
import subprocess
import sys
from dataclasses import asdict
from pathlib import Path
from textwrap import dedent

import pytest

import allomt

ROOT = Path(__file__).resolve().parents[1]
ENSEMBLE = "doi:10.1073/pnas.1120519109"
LINKAGE = "doi:10.1016/j.tibs.2008.05.009"
SHAPLEY = "doi:10.1515/9781400881970-018"
RELAXATION = "allomt:libretexts:physical-chemistry:28.6"
AURORA = {"doi:10.1002/anie.201704654", "doi:10.1039/c8sc03669a"}


def _forecast():
    return allomt.predict_ensemble_linkage(
        _context(),
        modulator="M",
        probe="P",
        states=[
            allomt.EnsembleBindingState("A", "left", 0.75, 1, 1, "control"),
            allomt.EnsembleBindingState("B", "right", 0.25, 9, 3, "control"),
        ],
    )


def _context():
    return allomt.BindingCycleContext(
        "receptor", "buffer", allomt.ThermodynamicQuantity(300, "K"), "1 mol/L"
    )


def _ids(items):
    return {item["id"] for item in items}


def _child(script, *, offline=False, data=""):
    flags = ["-I", "-B"]
    if offline:
        flags.append("-S")
    code = f"import sys\nsys.path.insert(0, {str(ROOT / 'src')!r})\n"
    subprocess.run(
        [sys.executable, *flags, "-c", code + dedent(script)],
        input=data,
        text=True,
        check=True,
    )


def test_fresh_import_and_calculation_without_optional_libraries():
    _child(
        """
        import allomt
        from importlib.util import find_spec
        assert find_spec("ackredit") is None
        q = allomt.ThermodynamicQuantity(300, "K")
        ctx = allomt.BindingCycleContext("receptor", "buffer", q, "1 mol/L")
        with allomt.attribution():
            result = allomt.assess_thermodynamic_coupling(
                ctx, probe="P", modulator="M", observations=[]
            )
        record = result.attribution
        assert record["status"] == "unavailable"
        assert "ackredit" not in record
        assert record["references"][0]["doi"] == "10.1016/j.tibs.2008.05.009"
        assert result.closure == "missing_path"
        """,
        offline=True,
    )


def test_offline_references_are_owned_by_results_and_do_not_define_equality():
    first = _forecast()
    second = _forecast()
    assert first.attribution["status"] == "offline"
    assert _ids(first.attribution["references"]) == {ENSEMBLE}
    saved = asdict(first)
    first.attribution["references"][0]["authors"].clear()
    first.attribution["uses"][0]["context"].clear()
    assert saved["attribution"] == second.attribution == _forecast().attribution
    assert first == second
    assert hash(first) == hash(second)


@pytest.mark.parametrize(
    "origin, expected, authors",
    [
        (
            "https://doi.org/10.7554/eLife.32766.006 | panel 2",
            "doi:10.7554/elife.32766",
            11,
        ),
        (
            "https://doi.org/10.7554/eLife.83477 | Table 1",
            "doi:10.7554/elife.83477",
            24,
        ),
        ("comment about https://doi.org/10.7554/eLife.83477", None, 0),
        ("https://doi.org/10.7554/eLife.32766.0061", None, 0),
    ],
)
def test_only_an_explicit_known_source_counts_once_for_a_binding_cycle(
    origin, expected, authors
):
    context = _context()
    observations = [
        allomt.ConditionalBinding(
            context,
            "P",
            ligand,
            "dissociation_constant",
            allomt.ThermodynamicQuantity(1, "mol/L"),
            origin,
        )
        for ligand in (None, "M")
    ]
    cycle = allomt.assess_thermodynamic_coupling(
        context, modulator="M", probe="P", observations=observations
    )
    refs = cycle.attribution["references"]
    assert [item["id"] for item in refs] == (
        [LINKAGE, expected] if expected else [LINKAGE]
    )
    assert cycle.probe_path.partner_free.provenance == origin
    if expected:
        assert len(refs[1]["authors"]) == authors
        assert cycle.attribution["uses"][1]["roles"] == ["data_source"]


def test_literature_credit_is_selective_in_the_offline_examples(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "examples"))
    import compare_reporter_fluctuations as fluctuations
    import compare_two_state_exchange as exchange

    variance = fluctuations.run()["F"]
    assert _ids(variance.attribution["references"]) == {SHAPLEY}
    assert all(
        item["roles"] == ["scientific_criterion"]
        for item in variance.attribution["uses"]
    )
    kinetics = exchange.run()["K"]
    assert _ids(kinetics.attribution["references"]) == {RELAXATION}
    assert kinetics.population.attribution == kinetics.attribution
    assert (
        kinetics.population.attribution["references"]
        is not kinetics.attribution["references"]
    )
    empirical, _ = exchange.aurora_a()
    early = empirical.compare_at_time(initial_population=0, delay=exchange.DELAY)
    for result in (empirical, early):
        data = result.attribution
        assert _ids(data["references"]) == AURORA | {RELAXATION}
        assert {
            use["item_id"] for use in data["uses"] if use["roles"] == ["data_source"]
        } == AURORA
        assert len(data["uses"]) == 3


def test_import_and_unrequested_recording_remain_lazy_with_tools_installed():
    _child(
        """
        import allomt
        assert "ackredit" not in sys.modules
        ctx = allomt.BindingCycleContext(
            "receptor", "buffer", allomt.ThermodynamicQuantity(300, "K"), "1 mol/L"
        )
        with allomt.attribution():
            pass
        result = allomt.assess_thermodynamic_coupling(
            ctx, probe="P", modulator="M", observations=[]
        )
        assert result.attribution["status"] == "offline"
        assert "ackredit" not in sys.modules
        """
    )


def test_direct_measurement_credit_does_not_claim_a_relaxation_calculation(monkeypatch):
    ackredit = pytest.importorskip("ackredit")
    monkeypatch.syspath_prepend(str(ROOT / "examples"))
    import compare_two_state_exchange as exchange

    with ackredit.session("caller"), allomt.attribution():
        example, _ = exchange.aurora_a()
        # Reuse a measured direction in its own enclosing capture.
        with ackredit.capture("one rate") as run:
            forward = allomt.compare_state_kinetics(
                example.forward.context,
                modulator=example.forward.modulator,
                observations=(example.forward.reference, example.forward.treated),
            )
        assert _ids(run.attribution.to_dict()["items"]) == AURORA
        assert _ids(forward.attribution["ackredit"]["items"]) == AURORA
        assert all(
            use["roles"] == ["data_source"] for use in forward.attribution["uses"]
        )
        with ackredit.capture("population") as run:
            context = example.population.context
            reading = allomt.StatePopulation(
                context,
                None,
                allomt.ThermodynamicQuantity(0.46, "dimensionless"),
                "https://doi.org/10.1039/C8SC03669A | Table 1",
            )
            observed = allomt.compare_state_populations(
                context,
                modulator=forward.modulator,
                observations=[reading],
            )
        assert observed.change is None
        assert _ids(run.attribution.to_dict()["items"]) == {"doi:10.1039/c8sc03669a"}
        assert _ids(example.attribution["ackredit"]["items"]) == AURORA | {RELAXATION}


def test_historical_methods_credit_each_result_and_only_the_reached_work(monkeypatch):
    ackredit = pytest.importorskip("ackredit")
    monkeypatch.syspath_prepend(str(ROOT / "examples"))
    import replay_laci_mutation_rescue as laci

    with ackredit.session("analysis"), allomt.attribution():
        report = laci.run()
        for row in report["controls"].values():
            assert _ids(row["attribution"]["ackredit"]["items"]) == {
                "doi:10.1073/pnas.1907869116"
            }
        for row in report["cases"]:
            assert _ids(row["attribution"]["ackredit"]["items"]) == {
                "doi:10.1073/pnas.1907869116",
                "doi:10.1371/journal.pcbi.1004771",
            }
        empty = allomt.combine_site_ranks({"one": {"x": 1}, "two": {"x": None}})
        assert not empty.rank_sums
        assert _ids(empty.attribution["ackredit"]["items"]) == {
            "allomt:borda:1784:elections"
        }
        assert len(ackredit.get_attribution().to_dict()["items"]) == 3


def test_real_reuse_nested_capture_and_evaluated_empty_result():
    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("caller"), ackredit.capture("workflow") as workflow:
        assert _forecast().attribution["status"] == "offline"
        assert not ackredit.get_attribution().to_dict()["items"]
        with allomt.attribution():
            first = _forecast()
            with allomt.attribution():
                second = _forecast()
            empty = allomt.assess_thermodynamic_coupling(
                _context(), modulator="M", probe="P", observations=[]
            )
        assert _forecast().attribution["status"] == "offline"
        assert _ids(ackredit.get_attribution().to_dict()["items"]) == {
            ENSEMBLE,
            LINKAGE,
        }
    assert _ids(workflow.attribution.to_dict()["items"]) == {ENSEMBLE, LINKAGE}
    assert _ids(empty.attribution["ackredit"]["items"]) == {LINKAGE}
    for result in (first, second):
        record = result.attribution
        assert record["status"] == "recorded"
        portable = record["ackredit"]
        assert _ids(portable["items"]) == {ENSEMBLE}
        assert portable["items"] == record["references"]
        assert portable["context"]["version"] == record["version"]
        assert portable["context"]["ackredit_version"] == ackredit.__version__
        assert portable["uses"][0]["used_by"] == "allomt.predict_ensemble_linkage"
    first.attribution["ackredit"]["items"][0]["authors"].clear()
    assert second.attribution["ackredit"]["items"][0]["authors"]
    assert "Motlagh" in workflow.attribution.report("bibtex")


def test_combined_bibliography_only_adds_aurora_sources_on_replay(monkeypatch):
    ackredit = pytest.importorskip("ackredit")
    monkeypatch.syspath_prepend(str(ROOT / "examples"))
    import cite_methods

    for include_aurora in (False, True):
        with ackredit.session("example"), allomt.attribution():
            records = cite_methods.calculate(include_aurora)
            assert all(row["status"] == "recorded" for row in records)
            snapshot = ackredit.get_attribution()
        expected = {ENSEMBLE, SHAPLEY, RELAXATION}
        if include_aurora:
            expected |= AURORA
        assert _ids(snapshot.to_dict()["items"]) == expected
        assert snapshot.report("bibtex").count("\n@") + 1 == len(expected)


def test_broken_provider_import_is_distinct_from_absence(monkeypatch):
    from allomt import _ackredit

    def broken_import():
        raise ModuleNotFoundError("provider dependency failed", name="transitive")

    monkeypatch.setattr(_ackredit, "_load_provider", broken_import)
    with allomt.attribution(), pytest.warns(Warning, match="Ackredit recording failed"):
        result = _forecast()
    assert result.attribution["status"] == "failed"
    assert result.attribution["diagnostic"]["exception_type"] == "ModuleNotFoundError"
    assert result == _forecast()


def test_failure_in_the_science_propagates_without_credit():
    ackredit = pytest.importorskip("ackredit")
    with ackredit.session("caller"):
        with pytest.raises(ValueError, match="one populated state"):
            with allomt.attribution():
                allomt.predict_ensemble_linkage(
                    _context(), modulator="M", probe="P", states=[]
                )
        assert not ackredit.get_attribution().to_dict()["items"]
        assert _forecast().attribution["status"] == "offline"


def test_failed_recorder_keeps_science_reports_diagnostic_and_has_no_fake_capture(
    monkeypatch,
):
    ackredit = pytest.importorskip("ackredit")

    def fail(*args, **kwargs):
        raise RuntimeError("private provider detail")

    monkeypatch.setattr(ackredit, "track_item", fail)
    with ackredit.session("failure"), allomt.attribution():
        with pytest.warns(Warning, match="Ackredit recording failed") as caught:
            result = _forecast()
        assert not ackredit.get_attribution().to_dict()["items"]
    assert result == _forecast()
    record = result.attribution
    assert record["status"] == "failed" and "ackredit" not in record
    assert _ids(record["references"]) == {ENSEMBLE}
    assert record["diagnostic"]["code"] == "ALLOMT-W001"
    assert record["diagnostic"]["exception_type"] == "RuntimeError"
    assert "private provider detail" not in str(caught[0].message) + json.dumps(record)


def test_fresh_reader_keeps_the_original_versions_and_does_not_track(monkeypatch):
    ackredit = pytest.importorskip("ackredit")
    from allomt import _ackredit

    monkeypatch.setattr(_ackredit, "_distribution_version", lambda: "0.1.0+original")
    with ackredit.session("producer"), allomt.attribution():
        payload = _forecast().attribution
    _child(
        """
        import json
        import ackredit
        assert "allomt" not in sys.modules
        with ackredit.session("reader"):
            saved = json.load(sys.stdin)
            record = ackredit.Attribution.from_dict(saved["ackredit"])
            assert record.to_dict()["context"]["version"] == "0.1.0+original"
            assert "10.1073/pnas.1120519109" in record.report("bibtex")
            assert not ackredit.get_attribution().to_dict()["items"]
            assert "allomt" not in sys.modules
        """,
        data=json.dumps(payload),
    )
