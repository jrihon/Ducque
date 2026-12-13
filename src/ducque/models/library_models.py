from enum import StrEnum
from pathlib import Path
from typing import Annotated

from pydantic import BaseModel, BeforeValidator

from ducque.io.pdb import PdbInput
from ducque.models.utils import enum_lower, path_exists


##
# The moiety type defines the model to validate with
# validation beforehand to optimise.
##
class MoietyType(StrEnum):
    SUGAR = "sugar"
    LINKER = "linker"
    NUCLEOBASE = "nucleobase"


##
# Moiety BaseModels
##
class MoleculeValidator(BaseModel):
    """Class to validate IO and parse molecules to the desired format."""

    entry_key: str
    file_path: Annotated[Path, BeforeValidator(path_exists)]
    moiety_type: Annotated[MoietyType, BeforeValidator(enum_lower)]

    def to_pdb(self) -> PdbInput:
        return PdbInput.from_path(self.file_path)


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
