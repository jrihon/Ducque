from pathlib import Path

import pytest

from ducque.library import Library
from ducque.library.library_handler import LibraryRepository
from ducque.models.library_models import DatabaseTables, LinkerRecord


@pytest.fixture
def snapshot_main_directory() -> Path:
    return Path("tests/test-data/snapshots")


@pytest.fixture
def library_handler_fixture(tmp_path) -> LibraryRepository:
    """Create a mock database location for the LibraryRepository, then pass it to Library()."""

    repository = LibraryRepository(
        ducque_db=Path(tmp_path) / "ducque_library.yml",
        user_db=Path(tmp_path) / "user_library.yml",
    )

    # Initialise the databases
    repository.ducque_db.touch()
    repository.user_db.touch()

    return repository


@pytest.fixture
def library_fixture(library_handler_fixture) -> Library:
    """Instance the Library() for its operations."""

    return Library(library_handler_fixture)


@pytest.fixture
def record_a() -> tuple[str, DatabaseTables, LinkerRecord]:
    """Instance the Library() for its operations."""

    return (
        "key_a",
        DatabaseTables.LINKER,
        LinkerRecord(
            atoms={
                "C1": ["1.00", "1.51", "0.28"],
                "C2": ["3.10", "2.51", "0.08"],
                "C3": ["1.80", "1.5", "0.8"],
            },
            atoms_for_ops=["C1", "C2", "C3"],
        ),
    )


@pytest.fixture
def record_b() -> tuple[str, str, LinkerRecord]:
    """Instance the Library() for its operations."""

    return (
        "key_b",
        DatabaseTables.LINKER,
        LinkerRecord(
            atoms={
                "N1": ["1.00", "1.51", "0.28"],
                "N2": ["3.10", "2.51", "0.08"],
                "N3": ["1.80", "1.5", "0.8"],
            },
            atoms_for_ops=["N1", "N2", "N3"],
        ),
    )
