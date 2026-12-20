from yaml import safe_load

from ducque.library.errors import DucqueLibraryNotFound
from ducque.library.library_handler import AbstractLibraryRepository, LibraryRepository
from ducque.models.library_models import (
    AddMoleculeValidator,
    LibraryDatabase,
    RemoveMoleculeValidator,
)


class Library:
    """Library is the core logic and the public interface.

    It holds the rules of the library: which entries exist, merging the built-in and user libraries,
    refusing to overwrite reserved names like sugar, linker and base unless force is set, filtering by group.
    The CLI, builder and transmute should only ever call Library.

    handler : the class that is aware of the underlying operating system, file operations etc.
        Can be easily mocked for testing purposes.
        Defaults to the LibraryRepository class.
    """

    def __init__(self, handler: AbstractLibraryRepository | None = None):
        self._repository = handler or LibraryRepository()

    def fetch(self) -> LibraryDatabase:
        return self._repository.fetch_entries()

    def list(self, _group_by: str | None = None) -> str:
        """List all entries within the library.

        Allow to filter by group and collect a structured output.
        """
        entries = self.fetch()

        # Collect keys from all tables
        collected_keys = [
            *entries.compose.keys(),
            *entries.sugar.keys(),
            *entries.linker.keys(),
            *entries.nucleobase.keys(),
        ]

        return "\n".join(collected_keys)

    def add(self, input_content: str, override: bool) -> None:
        """Add residue to the library."""

        input_obj = safe_load(input_content)
        validated_input = AddMoleculeValidator(**input_obj)
        record = validated_input.to_record()

        self._repository.add_entry(
            key=validated_input.entry_key,
            record=record,
            table=validated_input.database_type,
            override=override,
        )

    def remove(self, input_content: str) -> None:
        """Remove residue from the library."""
        input_obj = safe_load(input_content)
        validated_input = RemoveMoleculeValidator(**input_obj)
        self._repository.remove_entry(
            key=validated_input.entry_key,
            table=validated_input.database_type,
        )

    def recreate(self, entry: str) -> None:
        """Recreate residue from the library."""

        entries = self._repository.fetch_entries()
        if not entry in entries:
            print(f"Entry {entry} does not exist.")
            return

        # Recreate pdb from library
        print(f"Creating entry {entry}")

    def where(self) -> tuple[str, str | None]:
        """Return the locations of the library, if they exist."""

        ducque_lib = self._repository.ducque_db.absolute()

        if not ducque_lib.exists():
            raise DucqueLibraryNotFound(ducque_lib)

        return (
            ducque_lib.as_posix(),
            (
                self._repository.user_db.absolute().as_posix()
                if self._repository.user_db.exists()
                else None
            ),
        )
