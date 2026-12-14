from enum import StrEnum
from pathlib import Path
from typing import Annotated, Any

import typer
import yaml
from pydantic import BaseModel, BeforeValidator, TypeAdapter, ValidationError

from ducque.io.pdb import PdbInput
from ducque.library.errors import format_errors
from ducque.models.utils import enum_lower, path_exists


##
# The moiety type defines the model to validate with
# validation beforehand to optimise.
##
class MoietyType(StrEnum):
    SUGAR = "sugar"
    LINKER = "linker"
    NUCLEOBASE = "nucleobase"


class BackboneAngles(BaseModel):
    alpha: float
    beta: float
    gamma: float
    delta: float
    epsilon: float
    zeta: float
    nu: float | None = None


MoietyTypeField = Annotated[MoietyType, BeforeValidator(enum_lower)]


##
# Moiety BaseModels
##
class MoleculeValidatorMixin(BaseModel):
    """Class to validate IO and parse molecules to the desired format.

    entry_key: unique key to store the moiety with in the database.
    file_path: the path to the pdb file
    moiety_type: type of moiety to incorporate
    set_of_atoms : the list of atoms to use for 3D operations.
    """

    entry_key: str
    file_path: Annotated[Path, BeforeValidator(path_exists)]
    moiety_type: MoietyTypeField
    set_of_atoms: list[str]

    def to_pdb(self) -> PdbInput:
        return PdbInput.from_path(self.file_path)


moiety_type_field = TypeAdapter(MoietyTypeField)


class SugarValidator(MoleculeValidatorMixin):
    """Validator for the sugar moiety type."""

    # Rotational angles with which to rotate
    angles: BackboneAngles
    dihedrals: BackboneAngles


class LinkerValidator(MoleculeValidatorMixin): ...


class NucleobaseValidator(MoleculeValidatorMixin): ...


def validate_moiety_type(input_content: str) -> MoleculeValidatorMixin:
    """Factory function to validate the type of input, based on the MoietyType."""

    def _assert_molecule_type(py_obj: dict[str, Any]) -> type[MoleculeValidatorMixin]:
        moiety_type = moiety_type_field.validate_python(py_obj.get("moiety_type"))

        match moiety_type:
            case MoietyType.SUGAR:
                return SugarValidator
            case MoietyType.LINKER:
                return LinkerValidator
            case MoietyType.NUCLEOBASE:
                return NucleobaseValidator

    py_obj: dict[str, Any] = yaml.safe_load(input_content) or {}

    try:
        validator_cls = _assert_molecule_type(py_obj)
        return validator_cls.model_validate(py_obj)
    except ValidationError as err:
        typer.secho(format_errors(err), fg=typer.colors.RED, err=True)
        raise typer.Exit(code=1)


class CompositionValidator(BaseModel):
    """Compose the various nucleic acid molecules together.

    pairs_with: lets ducque know with which molecule to basepair
    """

    # Keys in the database
    sugar: str
    linker: str
    nucleobase: str

    residue_name: str
    pairs_with: list[str]
