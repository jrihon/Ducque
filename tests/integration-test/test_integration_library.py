from pathlib import Path

import yaml

from ducque.library import Library
from ducque.library.library_handler import LibraryRepository
from ducque.models.library_models import MoietyType

# from ducque.randomise.randomise import randomiser
# from ducque.refactorlater.process_cli_inputs import build, randomise


def test_add_and_then_remove_molecule(
    nucleobase_pdb_path: Path,
    mock_library_repository: LibraryRepository,
    tmp_path,
) -> None:
    """Test the addition of a molecule."""

    # snapshot.snapshot_dir = snapshot_main_directory
    entry_key = "test-entry"

    # Set up yaml input file
    content = {
        "entry_key": entry_key,
        "moiety_type": str(MoietyType.NUCLEOBASE),
        "file_path": str(nucleobase_pdb_path),
        "set_of_atoms": ["N9", "C1", "C8"],
    }
    yaml_string = yaml.safe_dump(content)
    yaml_file = Path(tmp_path) / "molecule-to-add.yml"
    yaml_file.write_text(yaml_string)

    # Add to library
    library = Library(mock_library_repository)
    library.add(yaml_file.read_text(), override=False)

    new_entry = library._repository.fetch_entries()

    assert len(new_entry) == 1

    # Remove from library
    library.remove(entry_key)

    refreshed_entry = library._repository.fetch_entries()
    assert len(refreshed_entry) == 0
