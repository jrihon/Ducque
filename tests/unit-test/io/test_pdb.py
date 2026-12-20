from pathlib import Path
from typing import Any

import pytest

from ducque.io.pdb import FileExtensionError, PdbInput


def test_pdbinput_parser_nucleobase(
    nucleobase_pdb_path: Path, nucleobase_parsed_output: dict[str, Any]
):

    pdb = PdbInput.from_path(nucleobase_pdb_path)

    assert pdb.to_db_object() == nucleobase_parsed_output


def test_pdbinput_parser_linker(
    linker_pdb_path: Path, linker_parsed_output: dict[str, Any]
):

    pdb = PdbInput.from_path(linker_pdb_path)

    assert pdb.to_db_object() == linker_parsed_output


def test_pdbinput_parser_nucleoside(
    nucleoside_pdb_path: Path, nucleoside_parsed_output: dict[str, Any]
):

    pdb = PdbInput.from_path(nucleoside_pdb_path)

    assert pdb.to_db_object() == nucleoside_parsed_output


@pytest.mark.xfail(raises=IndexError)
def test_pdb_faulty_input(file_with_faulty_line: Path):
    """A faulty line, will likely result in IndexError."""
    PdbInput.from_path(file_with_faulty_line)


@pytest.mark.xfail(raises=FileExtensionError)
def test_not_a_pdb_input(not_a_pdb_file):
    """Skip files that do not end on `.pdb`"""
    PdbInput.from_path(not_a_pdb_file)
