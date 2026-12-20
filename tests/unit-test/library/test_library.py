import pytest

from ducque.library import Library
from ducque.library.errors import DuplicateLibraryKeyError, NoLibraryKeyError
from ducque.library.library_handler import LibraryRepository
from ducque.models.library_models import DatabaseTables, LibraryDatabase, LinkerRecord


def test_where(library_fixture: Library):

    ducque_lib, user_lib = library_fixture.where()
    assert isinstance(ducque_lib, str)
    assert isinstance(user_lib, str)


def test_list(library_fixture: Library):

    library_fixture.list()


def test_library_addition(
    library_handler_fixture: LibraryRepository,
    record_a: tuple[str, DatabaseTables, LinkerRecord],
):
    """Test if molecule can be added to the library."""

    key, table, rec = record_a
    library_handler_fixture.add_entry(key=key, record=rec, table=table)


def test_library_addition_two_unique(
    library_handler_fixture: LibraryRepository,
    record_a: tuple[str, DatabaseTables, LinkerRecord],
    record_b: tuple[str, DatabaseTables, LinkerRecord],
):
    """Test if molecule can be added to the library."""

    key_a, table_a, rec_a = record_a
    key_b, table_b, rec_b = record_b

    library_handler_fixture.add_entry(key=key_a, table=table_a, record=rec_a)
    library_handler_fixture.add_entry(key=key_b, table=table_b, record=rec_b)

    db = LibraryDatabase(**library_handler_fixture._fetch_user_db())

    assert len(db.linker) == 2


def test_library_removal(
    library_handler_fixture: LibraryRepository,
    record_a: tuple[str, DatabaseTables, LinkerRecord],
):
    """Test if molecule can be removed from the library."""

    key, table, rec = record_a
    # Add
    library_handler_fixture.add_entry(key=key, record=rec, table=table)
    # Delete
    library_handler_fixture.remove_entry(key=key, table=table)


def test_library_addition_toggle_ducque_db_addition_and_removal(
    library_handler_fixture: LibraryRepository,
    record_a: tuple[str, DatabaseTables, LinkerRecord],
    monkeypatch: pytest.MonkeyPatch,
):
    """Test if molecule can be added to the ducque internal library."""

    # Set the environment variable for this test only; pytest restores it afterwards
    monkeypatch.setenv("DUCQUE_SECRET_TOGGLE", "set")

    key, table, rec = record_a
    library_handler_fixture.add_entry(key=key, record=rec, table=table)

    user_db = LibraryDatabase(**library_handler_fixture._fetch_user_db())
    ducque_db = LibraryDatabase(**library_handler_fixture._fetch_ducque_db())

    # Check it actually writes to the db
    assert len(user_db.linker) == 0
    assert len(ducque_db.linker) == 1

    # Remove the entry from ducque's db
    library_handler_fixture.remove_entry(key=key, table=table)

    user_db = LibraryDatabase(**library_handler_fixture._fetch_user_db())
    ducque_db = LibraryDatabase(**library_handler_fixture._fetch_ducque_db())

    # Check it actually writes to the db
    assert len(user_db.linker) == 0
    assert len(ducque_db.linker) == 0


@pytest.mark.xfail(raises=DuplicateLibraryKeyError)
def test_library_addition_duplicate(
    library_handler_fixture: LibraryRepository,
    record_a: tuple[str, DatabaseTables, LinkerRecord],
):
    """Raise error on adding a duplicate key."""

    key, table, record = record_a

    # First entry
    library_handler_fixture.add_entry(key=key, record=record, table=table)
    # Duplicate entry
    library_handler_fixture.add_entry(key=key, record=record, table=table)


@pytest.mark.xfail(raises=NoLibraryKeyError)
def test_library_removal_duplicate(library_handler_fixture: LibraryRepository):
    """Raise error on removal a non-existing key."""

    key = "definitely-non-existing-key"
    table = DatabaseTables.LINKER
    # Attempt at removing non-existing key
    library_handler_fixture.remove_entry(key=key, table=table)
