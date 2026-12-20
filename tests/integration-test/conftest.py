from pathlib import Path

import pytest

from ducque.library.library_handler import LibraryRepository


@pytest.fixture
def snapshot_main_directory() -> Path:
    return Path("tests/test-data/snapshots")


@pytest.fixture
def nucleobase_pdb_path() -> Path:
    return Path("tests/test-data/pdb/adenine.pdb")


@pytest.fixture
def linker_pdb_path() -> Path:
    return Path("tests/test-data/pdb/phosphate_linker.pdb")


@pytest.fixture
def nucleoside_pdb_path() -> Path:
    return Path("tests/test-data/pdb/dna_guanosine_2endo.pdb")


@pytest.fixture
def construct_dna_inputfile() -> Path:
    return Path("tests/test-data/construct/dna-homoduplex.binp")


@pytest.fixture
def construct_rna_inputfile() -> Path:
    return Path("tests/test-data/construct/rna-homoduplex.binp")


@pytest.fixture
def construct_dna_rna_inputfile() -> Path:
    return Path("tests/test-data/construct/dna-rna-heteroduplex.binp")


@pytest.fixture
def randomise_homo_inputfile() -> Path:
    return Path("tests/test-data/randomise/randomise-sequence-homo.rinp")


@pytest.fixture
def randomise_hetero_inputfile() -> Path:
    return Path("tests/test-data/randomise/randomise-sequence-hetero.rinp")


@pytest.fixture
def transmute_nucleoside_inputfile() -> Path:
    return Path("tests/test-data/transmute/transmute-nucleoside.tinp")


@pytest.fixture
def transmute_linker_inputfile() -> Path:
    return Path("tests/test-data/transmute/transmute-linker.tinp")


@pytest.fixture
def transmute_nucleobase_inputfile() -> Path:
    return Path("tests/test-data/transmute/transmute-nucleobase.tinp")


@pytest.fixture
def mock_library_repository(tmp_path) -> LibraryRepository:
    """Create a mock database location for the LibraryRepository, then pass it to Library()."""

    repository = LibraryRepository(
        ducque_db=Path(tmp_path) / "ducque_library.yml",
        user_db=Path(tmp_path) / "user_library.yml",
    )

    # Initialise the databases
    repository.ducque_db.touch()
    repository.user_db.touch()

    return repository
