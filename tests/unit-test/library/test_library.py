from typing import Any

import pytest

from ducque.library import Library
from ducque.library.errors import DuplicateLibraryKeyError, NoLibraryKeyError
from ducque.library.library_handler import LibraryRepository


def test_where(library_fixture: Library):

    ducque_lib, user_lib = library_fixture.where()
    assert isinstance(ducque_lib, str)
    assert isinstance(user_lib, str)


def test_list(library_fixture: Library):

    library_fixture.list()


def test_library_addition(
    library_handler_fixture: LibraryRepository,
    input_a: tuple[str, dict[str, Any]],
):
    """Test if molecule can be added to the library."""

    key, entry = input_a
    library_handler_fixture.add_entry(key=key, value=entry)


def test_library_addition_two_unique(
    library_handler_fixture: LibraryRepository,
    input_a: tuple[str, dict[str, Any]],
    input_b: tuple[str, dict[str, Any]],
):
    """Test if molecule can be added to the library."""

    key_a, entry_a = input_a
    key_b, entry_b = input_b

    library_handler_fixture.add_entry(key=key_a, value=entry_a)
    library_handler_fixture.add_entry(key=key_b, value=entry_b)

    db = library_handler_fixture._fetch_user_db()

    assert len(db) == 2


def test_library_removal(
    library_handler_fixture: LibraryRepository,
    input_a: tuple[str, dict[str, Any]],
):
    """Test if molecule can be removed from the library."""

    key, entry = input_a
    # Add
    library_handler_fixture.add_entry(key=key, value=entry)
    # Delete
    library_handler_fixture.remove_entry(key=key)


def test_library_addition_toggle_ducque_db_addition_and_removal(
    library_handler_fixture: LibraryRepository,
    input_a: tuple[str, dict[str, Any]],
    monkeypatch: pytest.MonkeyPatch,
):
    """Test if molecule can be added to the ducque internal library."""

    # Set the environment variable for this test only; pytest restores it afterwards
    monkeypatch.setenv("DUCQUE_SECRET_TOGGLE", "set")

    key_a, entry_a = input_a
    library_handler_fixture.add_entry(key=key_a, value=entry_a)

    user_db = library_handler_fixture._fetch_user_db()
    ducque_db = library_handler_fixture._fetch_ducque_db()

    # Check it actually writes to the db
    assert len(user_db) == 0
    assert len(ducque_db) == 1

    # Remove the entry from ducque's db
    library_handler_fixture.remove_entry(key=key_a)

    user_db = library_handler_fixture._fetch_user_db()
    ducque_db = library_handler_fixture._fetch_ducque_db()

    # Check it actually writes to the db
    assert len(user_db) == 0
    assert len(ducque_db) == 0


@pytest.mark.xfail(raises=DuplicateLibraryKeyError)
def test_library_addition_duplicate(
    library_handler_fixture: LibraryRepository,
    input_a: tuple[str, dict[str, Any]],
):
    """Raise error on adding a duplicate key."""

    key, entry = input_a

    # First entry
    library_handler_fixture.add_entry(key=key, value=entry)
    # Duplicate entry
    library_handler_fixture.add_entry(key=key, value=entry)


@pytest.mark.xfail(raises=NoLibraryKeyError)
def test_library_removal_duplicate(
    library_handler_fixture: LibraryRepository,
    input_a: tuple[str, dict[str, Any]],
):
    """Raise error on removal a non-existing key."""

    key, _ = input_a

    # First removal
    library_handler_fixture.remove_entry(key=key)
    # Attempt at removing non-existing key
    library_handler_fixture.remove_entry(key=key)
