from pathlib import Path

import yaml

from ducque.library import Library
from ducque.library.library_handler import LibraryRepository
from ducque.models.library_models import DatabaseTables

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
    database_type = str(DatabaseTables.NUCLEOBASE)

    # Set up yaml input file
    input_content = {
        "entry_key": entry_key,
        "database_type": database_type,
        "file_path": str(nucleobase_pdb_path),
        "atoms_for_ops": ["N9", "C4", "C8"],
    }
    input_yaml_string = yaml.safe_dump(input_content)
    input_yaml_file = Path(tmp_path) / "molecule-to-add.yml"
    input_yaml_file.write_text(input_yaml_string)

    # Add to library
    library = Library(mock_library_repository)
    library.add(input_yaml_file.read_text(), override=False)

    new_entry = library._repository.fetch_entries()

    assert len(new_entry.nucleobase) == 1
    assert len(new_entry.sugar) == 0
    assert len(new_entry.compose) == 0
    assert len(new_entry.linker) == 0

    # Remove from library
    output_content = {
        "entry_key": entry_key,
        "database_type": str(DatabaseTables.NUCLEOBASE),
    }
    output_yaml_string = yaml.safe_dump(output_content)
    output_yaml_file = Path(tmp_path) / "molecule-to-remove.yml"
    output_yaml_file.write_text(output_yaml_string)
    library.remove(output_yaml_file.read_text())

    refreshed_entry = library._repository.fetch_entries()
    assert len(refreshed_entry.nucleobase) == 0
    assert len(refreshed_entry.sugar) == 0
    assert len(refreshed_entry.compose) == 0
    assert len(refreshed_entry.linker) == 0
