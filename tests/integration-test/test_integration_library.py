from pathlib import Path

from ducque.library import Library
from ducque.library.library_handler import LibraryRepository
from ducque.models.library_models import MoietyType

# from ducque.randomise.randomise import randomiser
# from ducque.refactorlater.process_cli_inputs import build, randomise


def test_add_and_then_remove_molecule(
    nucleoside_pdb_path: Path,
    mock_library_repository: LibraryRepository,
    # tmp_path,
) -> None:
    """Test the addition of a molecule."""

    # snapshot.snapshot_dir = snapshot_main_directory
    entry_key = "test-entry"

    # Set up yaml input file
    content = {
        "entry_key": entry_key,
        "moiety_type": str(MoietyType.SUGAR),
        "file_path": str(nucleoside_pdb_path),
    }

    # Add to library
    library = Library(mock_library_repository)
    library.add(content, override=False)

    new_entry = library._repository.fetch_entries()

    assert len(new_entry) == 1

    # Remove from library
    library.remove(entry_key)

    refreshed_entry = library._repository.fetch_entries()
    assert len(refreshed_entry) == 0
