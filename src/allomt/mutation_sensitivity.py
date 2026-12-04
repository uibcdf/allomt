"""Assess functional loss of response to a matched allosteric intervention."""

from dataclasses import dataclass, replace

from .functional_modulation import (
    FunctionalAssay,
    FunctionalChange,
    FunctionalReadout,
    _difference,
    _finite,
    _neutral_margin,
)
from .functional_mutation import (
    ResidueSubstitution,
    _directional_requirement,
    _Goal,
    _match_variant_context,
    _Requirement,
    _variant_substitutions,
    _within_tolerance,
)


def _check_readout(readout, unit):
    if readout is not None:
        if not isinstance(readout, FunctionalReadout):
            raise TypeError("observations must be FunctionalReadout records")
        if readout.unit != unit:
            raise ValueError("observations must use the declared assay unit")


@dataclass(frozen=True)
class VariantInterventionResponse:
    """A construct's supplied probe endpoint without and with one intervention."""

    reference_construct: str
    assay: FunctionalAssay
    probe_only: FunctionalReadout | None
    with_intervention: FunctionalReadout | None
    substitutions: tuple[ResidueSubstitution, ...] = ()

    def __post_init__(self):
        substitutions = _variant_substitutions(
            self.reference_construct, self.assay.target, self.substitutions
        )
        object.__setattr__(self, "substitutions", substitutions)
        _check_readout(self.probe_only, self.assay.unit)
        _check_readout(self.with_intervention, self.assay.unit)


@dataclass(frozen=True)
class ProbeCapacityCheck:
    """An optional minimum on a secondary, unmodulated probe endpoint."""

    assay: FunctionalAssay
    minimum: float
    probe_only: FunctionalReadout | None

    def __post_init__(self):
        _check_readout(self.probe_only, self.assay.unit)
        object.__setattr__(
            self, "minimum", _finite(self.minimum, "probe capacity minimum")
        )


@dataclass(frozen=True)
class MutationSensitivity:
    """Loss of the expected functional response and its probe-function controls."""

    reference: VariantInterventionResponse
    variant: VariantInterventionResponse
    expected_direction: _Goal
    minimum_reference_effect: float
    minimum_loss: float
    probe_tolerance: float
    probe_capacity: ProbeCapacityCheck | None
    reference_effect: FunctionalChange | None
    variant_effect: FunctionalChange | None
    response_loss: FunctionalChange | None
    probe_change: FunctionalChange | None
    reference_requirement: _Requirement
    loss_requirement: _Requirement
    probe_requirement: _Requirement
    capacity_requirement: _Requirement | None
    status: _Requirement


def _capacity_requirement(check, assay) -> _Requirement | None:
    if check is None:
        return None
    if replace(check.assay, endpoint=assay.endpoint, unit=assay.unit) != assay:
        raise ValueError("probe capacity and variant require the same assay context")
    if check.probe_only is None or check.probe_only.bounds is None:
        return "unresolved"
    lower, upper = check.probe_only.bounds
    if lower >= check.minimum:
        return "met"
    if upper < check.minimum:
        return "failed"
    return "unresolved"


def assess_mutation_sensitivity(
    reference: VariantInterventionResponse,
    variant: VariantInterventionResponse,
    *,
    expected_direction: _Goal,
    minimum_reference_effect: float,
    minimum_loss: float,
    probe_tolerance: float,
    probe_capacity: ProbeCapacityCheck | None = None,
) -> MutationSensitivity:
    """Test for reduced allosteric response at a declared intervention exposure.

    Both constructs must share the probe, intervention (including level), assay
    conditions, site, endpoint definition and scale. A supplied endpoint can
    be a readout at a fixed probe level or a summary of a declared probe
    titration, such as pEC50. Quantities stay on their declared additive
    scale. This operation consumes observations and performs no curve fitting.

    Effects are intervention minus probe only. Response loss is positive when
    the variant weakens the expected directional effect (reference minus
    variant for an increase, variant minus reference for a decrease). The
    oriented reference effect and the loss must each strictly exceed their
    minimum. The unmodulated variant-minus-reference difference must lie
    within the inclusive probe tolerance. An optional secondary probe-only
    endpoint must meet its inclusive minimum in its own assay unit.

    Bounds must jointly cover the contributing observations for the intended
    interpretation. Missing values or bounds leave their criteria unresolved.
    A definite criterion failure determines the overall outcome. The report
    retains all constituent effects and outcomes for interpretation.
    """
    if expected_direction not in ("increase", "decrease"):
        raise ValueError("expected direction must be increase or decrease")
    minimum_reference_effect = _neutral_margin(minimum_reference_effect)
    minimum_loss = _neutral_margin(minimum_loss)
    probe_tolerance = _neutral_margin(probe_tolerance)
    _match_variant_context(reference, variant, reference.assay, variant.assay)
    capacity_requirement = _capacity_requirement(probe_capacity, variant.assay)

    reference_effect = _difference(reference.with_intervention, reference.probe_only)
    variant_effect = _difference(variant.with_intervention, variant.probe_only)
    loss = (
        _difference(reference_effect, variant_effect)
        if expected_direction == "increase"
        else _difference(variant_effect, reference_effect)
    )
    probe_change = _difference(variant.probe_only, reference.probe_only)
    reference_requirement = _directional_requirement(
        reference_effect, expected_direction, minimum_reference_effect
    )
    loss_requirement = _directional_requirement(loss, "increase", minimum_loss)
    probe_requirement = _within_tolerance(probe_change, probe_tolerance)
    requirements = (
        reference_requirement,
        loss_requirement,
        probe_requirement,
        capacity_requirement,
    )
    if "failed" in requirements:
        status = "failed"
    elif "unresolved" in requirements:
        status = "unresolved"
    else:
        status = "met"
    return MutationSensitivity(
        reference=reference,
        variant=variant,
        expected_direction=expected_direction,
        minimum_reference_effect=minimum_reference_effect,
        minimum_loss=minimum_loss,
        probe_tolerance=probe_tolerance,
        probe_capacity=probe_capacity,
        reference_effect=reference_effect,
        variant_effect=variant_effect,
        response_loss=loss,
        probe_change=probe_change,
        reference_requirement=reference_requirement,
        loss_requirement=loss_requirement,
        probe_requirement=probe_requirement,
        capacity_requirement=capacity_requirement,
        status=status,
    )
