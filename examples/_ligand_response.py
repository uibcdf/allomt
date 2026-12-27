"""Reconstruct the receptor responses in AlloMT #52 with MolSysSuite."""

import molsysmt as msm
import numpy as np
import pyunitwizard as puw
from _partner_mechanics import compare
from _remote_reporters import _clearance, _crop, _load
from scan_remote_pairs import _sites


def _forces(source, pairs):
    """One unit force per endpoint, directed away from the other endpoint."""
    coords = msm.get(
        source.system,
        element="atom",
        selection=list(source.ca.values()),
        structure_indices=0,
        coordinates=True,
    )
    xyz = puw.get_value(coords, to_unit="angstrom")[0]
    i, j = pairs.T
    vectors = xyz[i] - xyz[j]
    vectors /= np.linalg.norm(vectors, axis=1)[:, None]
    loads = np.zeros((len(pairs), len(xyz), 3))
    rows = np.arange(len(pairs))
    loads[rows, i], loads[rows, j] = vectors, -vectors
    return loads.reshape(len(pairs), -1).T


def _norms(b, i, c):
    return [float(np.linalg.norm(x)) for x in (b, i - b, c - b, c - i)]


def _measure_map(source, model, pairs, remote, expected):
    """Eliminate the mobile ligand before defining the receptor reference frame."""
    first = next(iter(source.ca))
    sites = np.array(pairs) - first
    loads = _forces(source, sites)
    tol = model["tolerance"]
    projector = None

    def project(net, _pairs, size, model):
        nonlocal projector
        axis = np.arange(size)
        receptor = (
            net
            if net.n_nodes == size
            else net.reduce(axis, environment_motion="relaxed")
        )
        np.testing.assert_array_equal(receptor.atom_indices, list(source.ca.values()))
        stiffness = receptor.get_force_constant_matrix()
        if len(net.get_eigenvalues()) != 3 * net.n_nodes - 6:
            raise ValueError("expected six rigid modes")
        compliance = net.get_covariance(nodes=axis, n_modes=model["modes"])
        # K_B G_B removes receptor translations and rotations. Use it on
        # both axes of the complex block to balance loads and to express
        # the relaxed solution in the receptor frame. Verify K_C G_C = P.
        if receptor is not net:
            compliance = projector @ compliance @ projector.T
        if projector is None:
            projector = stiffness @ compliance
        else:
            np.testing.assert_allclose(
                stiffness @ compliance, projector, atol=tol, rtol=0
            )
            np.testing.assert_allclose(
                stiffness @ projector, stiffness, atol=tol, rtol=0
            )
        fields = compliance @ loads
        np.testing.assert_allclose(stiffness @ fields, loads, atol=tol, rtol=0)
        return np.trace(stiffness), compliance, fields

    out = compare(
        source,
        source.heavy["B"],
        sites,
        expected["cutoff"],
        model,
        project,
        weights=[1],
    )
    if any(
        out[k] != expected[k] for k in ("footprint", "internal_edges", "cross_edges")
    ):
        raise ValueError("unexpected spring map")
    mobile = next(x["values"] for x in expected["C"] if x["weight"] == 1)
    results = out["B"], out["I"], out["C"][0]["values"]
    traces, operators, fields = zip(*results, strict=True)
    for response, variances in zip(
        fields, (expected["B"], expected["I"], mobile), strict=True
    ):
        np.testing.assert_allclose(
            np.sum(loads * response, axis=0), variances, atol=tol, rtol=0
        )

    remote_mask = np.isin(list(source.ca), remote)
    if not remote_mask[sites].all():
        raise ValueError("load outside the remote population")
    rows = []
    for column, (pair, indices) in enumerate(zip(pairs, sites, strict=True)):
        responses = [x[:, column] for x in fields]
        other = np.ones(len(source.ca), dtype=bool)
        other[indices] = False
        gap = (responses[2] - responses[1]).reshape(-1, 3)
        rows.append(
            [
                *pair,
                *_norms(*responses),
                float(np.linalg.norm(gap[other])),
                float(np.linalg.norm(gap[other & remote_mask])),
            ]
        )
    return {
        "added_trace": float(traces[2] - traces[0]),
        "operator": _norms(*operators),
        "loads": rows,
    }


def measure(plan, previous, structures):
    """Check the four PDBs and #50 contacts, then reuse the original ordered panels."""
    systems = {}
    for name, spec in plan["systems"].items():
        reference = previous["systems"][name]
        pairs = [p for panel in reference["panels"] for p in panel["pairs"]]
        first = spec["first"]
        maps = {}
        for alt in plan["locations"]:
            bound = _load(plan, spec, spec["bound"], spec["chain"], alt, structures)
            if _clearance(plan, spec, bound) != reference["geometry"][alt]:
                raise ValueError("inconsistent contact geometry")
            for chain in dict.fromkeys(c for c, _ in spec["references"]):
                end = max(n for c, n in spec["references"] if c == chain)
                free = _load(plan, spec, spec["free"], chain, alt, structures)
                if (
                    _crop(free, first, end).sequence
                    != _crop(bound, first, end).sequence
                ):
                    raise ValueError("inconsistent unoccupied receptor map")
            for item in reference["comparisons"]:
                last = item["last"]
                key = f"{last}.{alt}.{item['cutoff']}"
                maps[key] = _measure_map(
                    _crop(bound, first, last),
                    plan["model"],
                    pairs,
                    _sites(spec, reference, last),
                    item["bound"][alt],
                )
        systems[name] = maps
    return {
        "distance_unit": plan["distance_unit"],
        "unit": plan["model"]["unit"],
        "systems": systems,
    }


def verify(plan, previous, record, structures):
    """Verify the statistics on their original axes before replaying the report."""
    rebuilt = measure(plan, previous, structures)
    for name, maps in record["systems"].items():
        for key, expected in maps.items():
            observed = rebuilt["systems"][name][key]
            for field in ("added_trace", "operator", "loads"):
                np.testing.assert_allclose(
                    observed[field],
                    expected[field],
                    rtol=0,
                    atol=plan["model"]["tolerance"],
                )
