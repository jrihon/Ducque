from pathlib import Path
from typing import Any

import pytest


@pytest.fixture
def file_with_faulty_line() -> Path:
    return Path("tests/test-data/pdb/file-with-faulty-line.pdb")


@pytest.fixture
def not_a_pdb_file() -> Path:
    return Path("tests/test-data/pdb/not-a-pdb-file.txt")


@pytest.fixture
def nucleobase_pdb_path() -> Path:
    return Path("tests/test-data/pdb/adenine.pdb")


@pytest.fixture
def nucleobase_parsed_output() -> dict[str, Any]:
    """Output of the pdb.to_db_object() python object."""

    return {
        "C2": ["2.168", "-0.021", "-0.077"],
        "C4": ["0.379", "1.237", "0.076"],
        "C5": ["-0.460", "0.160", "0.031"],
        "C6": ["0.135", "-1.108", "-0.078"],
        "C8": ["-1.705", "1.862", "0.195"],
        "H2": ["3.247", "-0.041", "-0.118"],
        "H61": ["-0.084", "-3.135", "-0.211"],
        "H62": ["-1.574", "-2.227", "-0.093"],
        "H8": ["-2.540", "2.547", "0.225"],
        "N1": ["1.478", "-1.160", "-0.130"],
        "N3": ["1.726", "1.213", "0.025"],
        "N6": ["-0.565", "-2.250", "-0.132"],
        "N7": ["-1.782", "0.571", "0.108"],
        "N9": ["-0.417", "2.348", "0.181"],
    }


@pytest.fixture
def linker_pdb_path() -> Path:
    return Path("tests/test-data/pdb/phosphate_linker.pdb")


@pytest.fixture
def linker_parsed_output() -> dict[str, Any]:
    """Output of the pdb.to_db_object() python object."""
    return {
        "OP1": ["0.816", "0.973", "0.167"],
        "OP2": ["-1.026", "-0.603", "-0.474"],
        "P": ["0.209", "-0.370", "0.308"],
    }


@pytest.fixture
def nucleoside_pdb_path() -> Path:
    return Path("tests/test-data/pdb/dna_guanosine_2endo.pdb")


@pytest.fixture
def nucleoside_parsed_output() -> dict[str, Any]:
    """Output of the pdb.to_db_object() python object."""
    return {
        "C1'": ["1.085", "-0.275", "0.233"],
        "C2": ["-1.762", "2.984", "0.579"],
        "C2'": ["1.747", "-1.458", "0.932"],
        "C3'": ["2.941", "-1.737", "0.020"],
        "C4": ["-1.208", "0.827", "0.424"],
        "C4'": ["2.389", "-1.412", "-1.368"],
        "C5": ["-2.503", "0.366", "0.469"],
        "C5'": ["1.665", "-2.544", "-2.071"],
        "C6": ["-3.568", "1.297", "0.582"],
        "C8": ["-1.267", "-1.359", "0.301"],
        "H1": ["-3.769", "3.346", "0.713"],
        "H1'": ["1.355", "0.721", "0.584"],
        "H2'": ["1.427", "-2.386", "1.407"],
        "H2''": ["2.035", "-0.739", "1.699"],
        "H21": ["-2.195", "5.039", "0.712"],
        "H22": ["-0.545", "4.574", "0.595"],
        "H3'": ["3.247", "-2.777", "0.131"],
        "H4'": ["3.121", "-0.924", "-2.011"],
        "H5'": ["0.938", "-2.126", "-2.767"],
        "H5''": ["2.389", "-3.146", "-2.620"],
        "H8": ["-0.880", "-2.364", "0.220"],
        "N1": ["-3.092", "2.615", "0.632"],
        "N2": ["-1.515", "4.295", "0.642"],
        "N3": ["-0.764", "2.110", "0.473"],
        "N7": ["-2.532", "-1.025", "0.390"],
        "N9": ["-0.402", "-0.286", "0.315"],
        "O3'": ["4.016", "-0.879", "0.378"],
        "O4'": ["1.396", "-0.416", "-1.138"],
        "O5'": ["1.028", "-3.398", "-1.103"],
        "O6": ["-4.775", "1.083", "0.638"],
    }
