import os
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any, override

from platformdirs import user_data_path
from yaml import safe_dump, safe_load

from ducque.library.errors import DuplicateLibraryKeyError, NoLibraryKeyError
from ducque.models.library_models import DatabaseTables, DucqueRecord, LibraryDatabase

_DEFAULT_DUCQUE_DB = (
    Path(__file__).resolve().parent.parent / "assets" / "ducque_library.yml"
)


# Set locally to DUCQUE_SECRET_TOGGLE=foobar, or literaly anything else.
# WARNING: using this to override default ducque library entries,
# and carrying out updates through pip or straight from github
# will cause your overwritten entries to be reset.
def _secret_toggle_active() -> bool:
    """Read the toggle at call time, so changes to the environment are picked up."""
    return os.getenv("DUCQUE_SECRET_TOGGLE") is not None


class AbstractLibraryRepository(ABC):
    ducque_db: Path
    user_db: Path

    @abstractmethod
    def fetch_entries(self) -> LibraryDatabase: ...

    @abstractmethod
    def add_entry(
        self, key: str, record: DucqueRecord, table: DatabaseTables, override: bool
    ) -> None: ...

    @abstractmethod
    def remove_entry(self, key: str, table: DatabaseTables) -> None: ...


class LibraryRepository(AbstractLibraryRepository):
    """Handles IO operations of the library.

    This class should be kept simple.
    LibraryRepository is plumbing at the edge.
    It knows how entries are stored (YAML files, which directories, how to read, write and delete them)
    but nothing about what they mean.
    -> It's an implementation detail of Library

    ducque_lib : the library that comes with installing ducque.
            let's ducque know where it installed on the machine.
    user_lib : a location, defined by your OS, for a user-defined library.
            https://platformdirs.readthedocs.io/en/latest/platforms.html#user-directories
    """

    def __init__(self, ducque_db: Path | None = None, user_db: Path | None = None):
        self.ducque_db: Path = ducque_db or _DEFAULT_DUCQUE_DB
        self.user_db = (
            user_db or user_data_path("ducque") / "user_assets" / "ducque_library.yml"
        )

    def _fetch_ducque_db(self) -> dict[str, Any]:
        """Fetch only entries from the ducque db."""
        with open(self.ducque_db, "r") as db:
            return safe_load(db.read()) or {}

    def _fetch_user_db(self) -> dict[str, Any]:
        """Fetch only entries from the user-defined db"""
        if self.user_db.exists():
            with open(self.user_db, "r") as db:
                return safe_load(db.read()) or {}
        else:
            return {}

    @override
    def fetch_entries(self) -> LibraryDatabase:
        """Read all entries from the library.

        The user library can technically override, but we guarantee keys
        are unique across both databases.
        """
        ducque_db = LibraryDatabase.model_validate(self._fetch_ducque_db())
        user_db = LibraryDatabase.model_validate(self._fetch_user_db())
        return ducque_db.merged_with(user_db)

    @staticmethod
    def _write_to_db(database_path: Path, content: str):
        """Apply the change to the targetted database."""
        with database_path.open("w") as db:
            db.write(content)

    def _write_to_ducque_lib(self, content: dict[str, Any]):
        """Write to the ducque database"""
        content_yaml = safe_dump(content)
        self._write_to_db(self.ducque_db, content_yaml)

    def _write_to_user_lib(self, content: dict[str, Any]):
        """Write to the user-defined database."""
        content_yaml = safe_dump(content)

        if not self.user_db.exists():
            print(f"Creating user-defined library at location '{self.user_db}'.")
            self.user_db.parent.mkdir(parents=True, exist_ok=True)
            self.user_db.touch()

        self._write_to_db(self.user_db, content_yaml)

    @override
    def add_entry(
        self,
        key: str,
        record: DucqueRecord,
        table: DatabaseTables,
        override: bool = False,
    ) -> None:
        """Handles writing (addition of entry) to the library.

        Merge the two objects together, then write to disk.
        """
        print(f"Adding {key}")

        force_msg = "Use the '-f/--force' to override the entry."
        user_db = LibraryDatabase(**self._fetch_user_db())
        ducque_db = LibraryDatabase(**self._fetch_ducque_db())

        if _secret_toggle_active():
            db_table = ducque_db.table(table)
            if not key in db_table or override:
                db_table[key] = record  # updates a reference
                self._write_to_ducque_lib(ducque_db.dump())
                print(f"Successfully added {key} to ducque library.")
                return
            else:
                raise DuplicateLibraryKeyError(
                    f"Entry already exists in the Ducque's  library. {force_msg}"
                )
        else:
            db_table = user_db.table(table)
            if not key in db_table or override:
                db_table[key] = record
                self._write_to_user_lib(user_db.dump())
                print(f"Successfully added {key} to user library.")
            else:
                raise DuplicateLibraryKeyError(
                    f"Entry already exists in the User's defined library. {force_msg}"
                )

    @override
    def remove_entry(
        self,
        key: str,
        table: DatabaseTables,
    ) -> None:
        """Handles writing (removal of entry)to the library.

        Remove the entry from the object, then write to disk.
        """

        user_db = LibraryDatabase(**self._fetch_user_db())
        ducque_db = LibraryDatabase(**self._fetch_ducque_db())

        # Try the user library
        db_table = user_db.table(table)
        ducque_db_table = ducque_db.table(table)
        if key in db_table:
            _ = db_table.pop(key)
            self._write_to_user_lib(user_db.dump())
            print(f"Successfully deleted {key} from user library.")
            return

        # If developers are updating the library, a toggle needs to be active.
        # Users cannot delete entries from the original database.
        elif key in ducque_db_table and _secret_toggle_active():
            _ = ducque_db_table.pop(key)
            self._write_to_ducque_lib(ducque_db.dump())
            print(f"Successfully deleted {key} from ducque library.")
            return

        else:
            raise NoLibraryKeyError(
                f"Entry with key {key} does not exist in the ducque library."
            )
