"""Input checks and offline source records for the conformer and PDZ2 examples."""

import hashlib

PDZ = {
    "7QCX": "a7761f943ef49070107550d29656eb1193356d84c1eda07884a11fda11ed791e",
    "7QCY": "0951a939ffe198b2bef51755674dab867d098b6f4fe152bcb52c3c234c0ca794",
}


def verify_digest(path, digest):
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
            raise ValueError(f"unexpected input digest for {path.name}")


def pdb_source(code, title, year, authors):
    doi = f"10.2210/pdb{code}/pdb"
    return {
        "id": f"doi:{doi.lower()}",
        "type": "dataset",
        "title": title,
        "doi": doi,
        "year": year,
        "authors": authors,
    }


def pdz2_sources(*codes):
    authors = [
        "Ashkinadze, D.",
        "Kadavath, H.",
        "Chi, C.",
        "Friedmann, M.",
        "Strotz, D.",
        "Kumari, P.",
        "Minges, M.",
        "Cadalbert, R.",
        "Koenigl, S.",
        "Guentert, P.",
        "Voegeli, B.",
        "Riek, R.",
    ]
    entries = {
        "7QCX": "Two-state liquid NMR structure of a PDZ2 domain from hPTP1E, apo form",
        "7QCY": "Two-state liquid NMR structure of a PDZ2 domain from hPTP1E, complexed with RA-GEF2 peptide",
    }
    year = 2022
    # Source of the choice of the two lysines, separate from the PDB depositors.
    yield {
        "id": "doi:10.1038/s41467-022-33687-x",
        "type": "article",
        "doi": "10.1038/s41467-022-33687-x",
        "title": "Atomic resolution protein allostery from the multi-state structure of a PDZ domain",
        "authors": [
            *authors[:2],
            "Pokharna, A.",
            "Chi, C.N.",
            *authors[3:8],
            "Königl, S.",
            "Güntert, P.",
            "Vögeli, B.",
            "Riek, R.",
        ],
        "year": 2022,
        "journal": "Nature Communications",
        "volume": "13",
        "pages": "6232",
    }
    yield {
        "id": "doi:10.1371/journal.pone.0265194",
        "type": "article",
        "doi": "10.1371/journal.pone.0265194",
        "title": "SenseNet, a tool for analysis of protein structure networks obtained from molecular dynamics simulations",
        "authors": ["Schneider, Markus", "Antes, Iris"],
        "year": 2022,
        "journal": "PLOS ONE",
        "volume": "17",
        "pages": "e0265194",
    }
    for code in codes:
        yield pdb_source(code, entries[code], year, authors)


# Use the same project records as the providers. The local version identifies
# the executing code separately from a project's concept DOI.
SOFTWARE = {
    "molsysmt": {
        "title": "MolSysMT",
        "authors": ["Prada-Gracia, Diego", "Moreno-Vargas, Liliana M."],
        "doi": "10.5281/zenodo.1298752",
        "url": "https://github.com/uibcdf/molsysmt",
    },
    "pyunitwizard": {
        "title": "UIBCDF/PyUnitWizard",
        "authors": [
            "Prada-Gracia, Diego",
            "Ibarrola-Sánchez, Daniel",
            "Moreno-Vargas, Liliana M.",
        ],
        "doi": "10.5281/zenodo.8092688",
        "url": "https://github.com/uibcdf/pyunitwizard",
    },
    "openmm": {"title": "OpenMM", "url": "https://openmm.org"},
    "netcdf4": {"title": "netCDF4", "url": "https://unidata.github.io/netcdf4-python/"},
    "numpy": {"title": "NumPy", "url": "https://numpy.org/"},
    "biopython": {
        "title": "Biopython",
        "doi": "10.1093/bioinformatics/btp163",
        "url": "https://biopython.org/",
    },
    "gemmi": {
        "title": "GEMMI: A library for structural biology",
        "authors": ["Wojdyr, Marcin"],
        "doi": "10.21105/joss.04200",
        "url": "https://github.com/project-gemmi/gemmi",
    },
    "scipy": {
        "title": "SciPy",
        "doi": "10.1038/s41592-019-0686-2",
        "url": "https://scipy.org/",
    },
}


def credit_software(ackredit, name, version, use):
    key = f"software:{name.lower()}:{version}"
    ackredit.register_item(
        id=key, type="software", version=version, **SOFTWARE[name.lower()]
    )
    ackredit.track_item(
        key,
        roles=["executed_software"],
        context={"software": name, "version": version, "use": use},
    )
