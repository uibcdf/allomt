"""Compare the modeled response of a functional region across receptor states."""

from collections.abc import Callable, Iterable, Mapping
from copy import deepcopy
from dataclasses import dataclass
from typing import Any, Protocol

from .site_assessment import (
    ReceptorContext,
    SiteAssessment,
    _atoms,
    _index,
    _PerturbationResponse,
    assess_sites,
)


class _PairedResponse(Protocol):
    attribution: dict

    def rows(self) -> Iterable[Mapping[str, Any]]: ...


@dataclass(frozen=True)
class ReceiverChange:
    """Change in self-normalized PRS at a matched functional receiver."""

    reference_atom: int
    member_atom: int
    reference_group: int | None
    member_group: int | None
    normalized_prs_change: float | None


@dataclass(frozen=True)
class SiteStateComparison:
    """Paired mechanical evidence for one site and one functional region."""

    site_id: str
    reference: SiteAssessment
    member: SiteAssessment
    changes: tuple[ReceiverChange, ...]
    attribution: dict


def _check_model_settings(reference, member):
    if not (reference.normalized and member.normalized):
        raise ValueError("state comparison requires self-normalized PRS in both states")
    if reference.n_modes != member.n_modes:
        raise ValueError("state comparison requires the same number of positive modes")
    for key in ("type", "cutoff", "spring", "boundary"):
        if key not in reference.metadata or key not in member.metadata:
            raise ValueError(
                f"both PRS responses must record the model setting {key!r}"
            )
        if reference.metadata[key] != member.metadata[key]:
            raise ValueError(f"state comparison requires matching PRS {key!r} settings")


def _correspondence(reference, original_atoms, atom_map, member_size):
    required = (
        set(reference.source_atoms)
        | set(reference.receiver_atoms)
        | set(original_atoms)
    )
    if not required <= atom_map.keys():
        raise ValueError("atom_map must cover the reference selections and PRS axes")
    mapping = {atom: _index(atom_map[atom], "atom_map") for atom in required}
    _atoms(mapping.values(), "atom_map member indices", member_size)
    return mapping


def compare_site_states(
    reference_response: _PerturbationResponse,
    member_response: _PerturbationResponse,
    *,
    reference_receptor: ReceptorContext,
    member_receptor: ReceptorContext,
    site_id: str,
    site_atoms: Iterable[int],
    functional_atoms: Iterable[int],
    atom_map: Mapping[int, int],
    summarize: Callable[..., _PairedResponse],
) -> SiteStateComparison:
    """Compare the same perturbation site and functional region in two states.

    Supply original atom indices in the reference receptor and an explicit
    one-to-one correspondence to the second prepared receptor. Both PRS inputs
    use the same settings and mapped source and receiver populations. The
    site's modeled sources and functional receivers must agree after projection.
    Pass ``elastnetmt.summarize_prs_robustness`` as ``summarize``. The provider
    computes member minus reference over paired finite off-diagonal entries.
    Both assessments retain original selections, mapping coverage and settings.
    Changes describe self-normalized mechanical response at functional receivers.
    """
    _check_model_settings(reference_response, member_response)
    reference = assess_sites(
        reference_response,
        receptor=reference_receptor,
        sites={site_id: site_atoms},
        functional_atoms=functional_atoms,
    )
    (ref_site,) = reference.sites
    mapping = _correspondence(
        reference_response,
        ref_site.site_atoms + reference.functional_atoms,
        atom_map,
        len(member_receptor.atom_groups),
    )
    member = assess_sites(
        member_response,
        receptor=member_receptor,
        sites={site_id: tuple(mapping[atom] for atom in ref_site.site_atoms)},
        functional_atoms=tuple(mapping[atom] for atom in reference.functional_atoms),
    )
    (member_site,) = member.sites
    member_receivers = {row.atom_index: row for row in member_site.receivers}
    if not (ref_site.source_atoms and ref_site.receivers):
        raise ValueError(
            "state comparison requires mapped site sources and functional receivers"
        )
    if {mapping[atom] for atom in ref_site.source_atoms} != set(
        member_site.source_atoms
    ):
        raise ValueError("state comparison requires the same mapped site sources")
    if {
        mapping[row.atom_index] for row in ref_site.receivers
    } != member_receivers.keys():
        raise ValueError(
            "state comparison requires the same mapped functional receivers"
        )

    paired = summarize(
        {site_id: reference_response},
        {site_id: member_response},
        atom_map=mapping,
        source_atoms=ref_site.source_atoms,
        measure="normalized",
    )
    rows = {row["reference_atom"]: row for row in paired.rows()}
    changes = []
    for ref_receiver in ref_site.receivers:
        member_atom = mapping[ref_receiver.atom_index]
        row = rows.get(ref_receiver.atom_index)
        if row is None or row["member_atom"] != member_atom:
            raise ValueError(
                "paired response must preserve the functional receiver correspondence"
            )
        changes.append(
            ReceiverChange(
                ref_receiver.atom_index,
                member_atom,
                ref_receiver.group_index,
                member_receivers[member_atom].group_index,
                row["median_delta"],
            )
        )
    return SiteStateComparison(
        site_id, reference, member, tuple(changes), deepcopy(paired.attribution)
    )
