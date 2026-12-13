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


MoietyTypeField = Annotated[MoietyType, BeforeValidator(enum_lower)]

moiety_type_field = TypeAdapter(MoietyTypeField)


##
# Moiety BaseModels
##
class MoietyValidatorMixin(BaseModel):
    """Class to use as base to inherit from, for the validator."""

    entry_key: str
    file_path: Annotated[Path, BeforeValidator(path_exists)]
    moiety_type: MoietyTypeField

    def to_pdb(self) -> PdbInput:
        return PdbInput.from_path(self.file_path)


class SugarValidator(MoietyValidatorMixin): ...


class LinkerValidator(MoietyValidatorMixin): ...


class NucleobaseValidator(MoietyValidatorMixin): ...


# Collect into single type
type MoleculeValidator = SugarValidator | LinkerValidator | NucleobaseValidator


def validate_moiety_type(yaml_content: str) -> MoleculeValidator:
    """Factory function to validate the type of input, based on the MoietyType."""

    def _assert_molecule_type(py_obj: dict[str, Any]) -> type[MoleculeValidator]:
        """Use the `moiety_type_field` to validate the input molecule type.

        This pydantic.TypeAdapter is used to parse the given dict.
        This only checks for the `moiety_type` field, to do an initial check.
        """
        moiety_type = moiety_type_field.validate_python(py_obj)

        match moiety_type:
            case MoietyType.SUGAR:
                return SugarValidator
            case MoietyType.LINKER:
                return LinkerValidator
            case MoietyType.NUCLEOBASE:
                return NucleobaseValidator

    py_obj: dict[str, Any] = yaml.safe_load(yaml_content)
    validator_cls = _assert_molecule_type(py_obj)

    try:
        return validator_cls.model_validate(py_obj)
    except ValidationError as err:
        typer.secho(format_errors(err), fg=typer.colors.RED, err=True)
        raise typer.Exit(code=1)


class CompositionValidator(BaseModel):
    """Compose the various nucleic acid molecules together."""

    # Keys in the database
    sugar: str
    linker: str
    nucleobase: str

    # Atoms of the moiety with which to rotate
    nucleobase_set_atoms: list[str]
    backbone_set_atoms: list[str]
    linker_set_atoms: list[str]

    # Rotational angles with which to rotate
    backbone_set_angles: list[float]
    backbone_set_dihedrals: list[float]

    residue_name: str
