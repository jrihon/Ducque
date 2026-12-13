from pathlib import Path
from typing import Annotated

import typer
from yaml import safe_load

from ducque.library.library import Library
from ducque.models.library_models import CompositionValidator

library_app = typer.Typer(help="Manage the nucleotide library.")


@library_app.command(help="Lists all entries in the library.")
def list():
    """List all entries currently existing in the library."""
    entries = Library().list_entries()
    print(entries)


@library_app.command()
def add(
    yaml_file: Annotated[
        Path,
        typer.Argument(
            exists=True, help="Input file to add molecule to database, YAML format."
        ),
    ],
    override: Annotated[
        bool, typer.Option(help="Override existing keys in the database.")
    ] = False,
):
    """Add a molecule to the library."""

    print(f"Adding {yaml_file}")
    if override:
        print("Override activated!")

    input_content = safe_load(yaml_file)
    Library().add(input_content, override)


@library_app.command()
def remove(yaml_file: str):
    """Remove a molecule from the library."""
    print(f"Removing {yaml_file}")
    Library().remove(yaml_file)


@library_app.command()
def recreate(entry: str):
    """Recreate a molecule, pdb-formatted, from the library."""
    Library().recreate(entry)
    print("molecule recreated from : ")


@library_app.command()
def where() -> None:
    """Tell the user where the ducque libraries are installed."""

    void = "⭕"
    correct = "✅"
    ducque_lib, user_lib = Library().where()

    print(f"{correct} directory exists at '{ducque_lib}'")

    if user_lib is not None:
        print(f"{correct} directory created at '{user_lib}'")
    else:
        print(f"{void} directory not yet created.")


@library_app.command()
def compose() -> None:
    _ = CompositionValidator(
        nucleobase="",
        linker="",
        sugar="",
        residue_name="",
        nucleobase_set_atoms=[""],
        backbone_set_atoms=[""],
        linker_set_atoms=[""],
        backbone_set_angles=[0.1],
        backbone_set_dihedrals=[0.1],
    )
