"""Rebuild the two-centre orientation experiment on the two pinned MBP structures."""

import molsysmt as msm
import numpy as np
import pyunitwizard as puw
from _mbp_maltose import _load


def _distances(first, second):
    """Compare probe positions in the same MBP frame, in angstroms."""
    lengths = msm.structure.get_distances(
        puw.quantity(first[None], "angstrom"),
        molecular_system_2=puw.quantity(second[None], "angstrom"),
        pbc=False,
        parallel=False,
        num_threads=1,
        use_gpu=False,
    )
    return puw.get_value(lengths, to_unit="angstrom")[0]


def _anchors(source, pair, radii):
    coords = msm.get(
        source.system, element="atom", structure_indices=0, coordinates=True
    )
    xyz = puw.get_value(coords, to_unit="angstrom")[0]
    sites = {n: {} for n in pair}
    keep = []
    for i in source.heavy["A"]:
        n = int(source.fields["group_id"][i])
        if n in sites:
            name = source.fields["atom_name"][i]
            if name not in {"N", "CA", "C", "O", "CB"}:
                continue
            if name in sites[n]:
                raise ValueError("duplicate MBP anchor atom")
            sites[n][name] = i
        keep.append(i)
    for (n, atoms), radius in zip(sites.items(), radii, strict=True):
        if source.sequence[n] != "GLU" or len(atoms) != 5:
            raise ValueError("unexpected MBP anchor")
        ca, cb = atoms["CA"], atoms["CB"]
        vectors = msm.structure.get_vectors(
            source.system,
            selection=[[ca, cb], [ca, atoms["N"]]],
            pairs=True,
            structure_indices=0,
            pbc=False,
            parallel=False,
            num_threads=1,
        )
        axis, ref = puw.get_value(vectors, to_unit="angstrom")[0]
        # Put the only two exclusions for the first joint first.
        env = xyz[[ca, cb, *(i for i in keep if i not in (ca, cb))]]
        near = _distances(xyz[cb][None], env)[0] <= radius
        yield xyz[cb], axis, ref, env[near], xyz[source.heavy["B"]]


def _orientations(anchor, model, site):
    cb, axis, ref, _, _ = anchor
    bins = model["bins"]
    phi = 2 * np.pi * (np.arange(bins) + model["phase"])[:, None] / bins

    def sweep(u, reference, bend):
        # Project the reference into the azimuthal plane through a double cross.
        normal = np.cross(u, reference)
        norm = np.linalg.norm(normal, axis=-1, keepdims=True)
        if np.any(norm < 1e-10):
            raise ValueError("undefined probe azimuth")
        normal = normal / norm
        plane = np.cos(phi) * np.cross(normal, u) + np.sin(phi) * normal
        angle = np.deg2rad(bend)
        return np.cos(angle) * u + np.sin(angle) * plane

    u = axis / np.linalg.norm(axis)
    first = sweep(u, ref, model["bend"])
    joint = cb + model["first_length"][site] * first
    second = sweep(first[:, None, :], u, model["turn"][site])
    centers = joint[:, None, :] + model["reach"][site] * second
    return joint, centers


def _screen(anchor, model, site):
    _, _, _, receptor, sugar = anchor
    joint, centers = _orientations(anchor, model, site)
    limits = (
        model["first_clearance"],
        model["mid_clearance"],
        model["center_clearance"][site],
    )

    def allowed(local, skip):
        ok = _distances(joint, local[skip:]).min(axis=1) >= limits[0]
        mask = np.zeros(centers.shape[:2], dtype=bool)
        if ok.any():
            end = centers[ok]
            mid = (joint[ok, None, :] + end) / 2
            # Bound the temporary point-by-atom matrices also on the fine grid.
            valid = np.ones(end.size // 3, dtype=bool)
            chunk = max(1, 2_000_000 // len(local))
            for positions, limit in zip((mid, end), limits[1:], strict=True):
                points = positions.reshape(-1, 3)
                for i in range(0, len(points), chunk):
                    d = _distances(points[i : i + chunk], local)
                    valid[i : i + chunk] &= d.min(axis=1) >= limit
            mask[ok] = valid.reshape(end.shape[:2])
        return mask

    receptor_ok = allowed(receptor, 2)
    with_ligand = receptor_ok.copy()
    if len(sugar):
        with_ligand &= allowed(sugar, 0)
    return centers, receptor_ok, with_ligand


def _moments(donor, metal):
    """Uniform product measure. Rows index donor orientations, columns index metal."""
    if not len(donor) or not len(metal):
        raise ValueError("empty orientation support")
    rows = []
    sums = np.zeros(len(metal))
    squares = 0.0
    # Centre the second moment around 40 A to keep cancellation small.
    chunk = max(1, 2_000_000 // len(metal))
    for i in range(0, len(donor), chunk):
        shifted = _distances(donor[i : i + chunk], metal) - 40
        rows.append(shifted.mean(axis=1))
        sums += shifted.sum(axis=0)
        squares += np.sum(shifted**2)
    means = np.concatenate(rows)
    variance = squares / (len(donor) * len(metal)) - means.mean() ** 2
    return {
        "counts": [len(donor), len(metal)],
        "mean": round(float(40 + means.mean()), 8),
        "sd": round(float(np.sqrt(variance)), 8),
        "conditional_mean_variances": [
            round(float(np.var(v)), 8) for v in (means, sums / len(donor))
        ],
    }


def _experiment(anchors, model):
    clouds = {name: [] for name in ("A", "B", "C", "common_A", "common_C")}
    for site, (free, bound) in enumerate(zip(*anchors, strict=True)):
        x, a, _ = _screen(free, model, site)
        y, b, c = _screen(bound, model, site)
        both = a & c
        clouds["A"].append(x[a])
        clouds["B"].append(y[b])
        clouds["C"].append(y[c])
        clouds["common_A"].append(x[both])
        clouds["common_C"].append(y[both])
    return {name: _moments(*cloud) for name, cloud in clouds.items()}


def measure(plan, prior, structures):
    """Check identity and units before generating any state or control."""
    if plan["length_unit"] != "angstrom" or plan["angle_unit"] != "degree":
        raise ValueError("unexpected probe units")
    free, bound = (_load(prior, structures, code) for code in ("1OMP", "1ANF"))
    if free.sequence != bound.sequence or plan["pair"] != [322, 278]:
        raise ValueError("incompatible MBP sites")
    models = {k: plan["model"] | v for k, v in plan["settings"].items()}
    # The triangle inequality gives an upper bound on every steric check
    # measured from CB. Keep all 23 ligand atoms as an independent control.
    radii = [
        max(
            m["first_length"][i]
            + m["reach"][i]
            + max(m["center_clearance"][i], m["first_clearance"], m["mid_clearance"])
            for m in models.values()
        )
        for i in (0, 1)
    ]
    anchors = [list(_anchors(s, plan["pair"], radii)) for s in (free, bound)]
    separation = [float(_distances(a[0][None], b[0][None])[0, 0]) for a, b in anchors]
    if min(separation) <= sum(radii):
        raise ValueError("independence requires separated probe volumes")
    sugar = [float(_distances(a[0][None], a[4]).min()) for a in anchors[1]]
    return {
        "length_unit": "angstrom",
        "variance_unit": "angstrom**2",
        "pair": plan["pair"],
        "cb_separation": [round(v, 8) for v in separation],
        "cb_to_sugar": [round(v, 8) for v in sugar],
        "screening_radii": radii,
        "settings": {name: _experiment(anchors, m) for name, m in models.items()},
    }
