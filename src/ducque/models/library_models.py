from enum import StrEnum
from pathlib import Path
from typing import Annotated

from pydantic import BaseModel, BeforeValidator, TypeAdapter

from ducque.io.pdb import Pdb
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

    def to_pdb(self) -> Pdb:
        return Pdb.from_path(self.file_path)


class SugarValidator(MoietyValidatorMixin): ...


class LinkerValidator(MoietyValidatorMixin): ...


class NucleobaseValidator(MoietyValidatorMixin): ...


# Collect into single type
type MoleculeValidator = SugarValidator | LinkerValidator | NucleobaseValidator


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
