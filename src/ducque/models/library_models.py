from enum import StrEnum
from pathlib import Path
from typing import Annotated, Any

import yaml
from pydantic import (
    BaseModel,
    BeforeValidator,
    ConfigDict,
)

from ducque.io.pdb import PdbInput
from ducque.models.utils import enum_lower, path_exists

Coordinates = tuple[float, float, float]


class DatabaseTables(StrEnum):
    """Enum to organise all database tables possible.

    Duplication to MoietyType, but not worth the hassle of inventing a
    cool python trick to unduplicate. Sometimes simple is better."""

    SUGAR = "sugar"
    LINKER = "linker"
    NUCLEOBASE = "nucleobase"
    COMPOSE = "compose"


class BackboneAngles(BaseModel):
    alpha: float
    beta: float
    gamma: float
    delta: float
    epsilon: float
    zeta: float
    nu: float | None = None


class MoleculeRecordMixin(BaseModel):
    """Class to validate IO and parse molecules to the desired format.

    set_of_atoms : the list of atoms to use for 3D operations.
    atoms : key-value pair of atom name and coordinate of the whole molecule.
    """

    model_config = ConfigDict(
        extra="forbid"
    )  # inherited by Sugar/Linker/NucleobaseRecord
    atoms_for_ops: list[str]
    atoms: dict[str, Coordinates]


class SugarRecord(MoleculeRecordMixin):
    """Validator for the sugar moiety type."""

    # Rotational angles with which to rotate
    angles: BackboneAngles
    dihedrals: BackboneAngles


class LinkerRecord(MoleculeRecordMixin): ...


class NucleobaseRecord(MoleculeRecordMixin): ...


type DucqueRecord = SugarRecord | LinkerRecord | NucleobaseRecord | CompositionRecord


class CompositionRecord(BaseModel):
    """Compose the various nucleic acid molecules together.
    residue_name is the key.

    pairs_with: lets ducque know with which molecule to basepair
    """

    sugar: str
    linker: str
    nucleobase: str
    pairs_with: list[str]


_INPUT_ONLY = {"entry_key", "file_path", "database_type"}
_RECORD_FOR = {
    DatabaseTables.SUGAR: SugarRecord,
    DatabaseTables.LINKER: LinkerRecord,
    DatabaseTables.NUCLEOBASE: NucleobaseRecord,
}


class AddMoleculeValidator(BaseModel):
    """Class to validate IO and parse molecules to the desired format.

    entry_key: unique key to store the moiety with in the database.
    file_path: the path to the pdb file
    moiety_type: type of moiety to incorporate
    set_of_atoms : the list of atoms to use for 3D operations.
    """

    model_config = ConfigDict(
        extra="allow"
    )  # keep angles/dihedrals etc. for the record
    entry_key: str
    file_path: Annotated[Path, BeforeValidator(path_exists)]
    database_type: Annotated[DatabaseTables, BeforeValidator(enum_lower)]
    atoms_for_ops: list[str]

    def _parse_pdb(self) -> dict[str, Coordinates]:
        """Parse the pdb file and check for expected atoms in the input file."""
        atoms = PdbInput.from_path(self.file_path).deconstruct()

        # Check atoms are present in given input pdb file.
        for afo in self.atoms_for_ops:
            if afo not in atoms:
                raise ValueError(f"{afo} not found in content of {self.file_path}.")
        return atoms

    def to_record(self) -> DucqueRecord:
        data = self.model_dump(exclude=_INPUT_ONLY)
        data["atoms"] = self._parse_pdb()
        return _RECORD_FOR[self.database_type].model_validate(data)


class RemoveMoleculeValidator(BaseModel):
    """Validate input removal of a key in a particular table."""

    entry_key: str
    database_type: Annotated[DatabaseTables, BeforeValidator(enum_lower)]


class LibraryDatabase(BaseModel):
    """One YAML file = one LibraryDocument.

    Field names == DatabaseTables values.

    The unique keys in the dictionary will be the respective residue name
    or the assigned name for the molecular record."""

    schema_version: int = 1
    sugar: dict[str, SugarRecord] = {}
    linker: dict[str, LinkerRecord] = {}
    nucleobase: dict[str, NucleobaseRecord] = {}
    compose: dict[str, CompositionRecord] = {}

    @classmethod
    def from_yaml(cls, text: str) -> "LibraryDatabase":
        return cls.model_validate(yaml.safe_load(text) or {})

    def to_yaml(self) -> str:
        return yaml.safe_dump(self.model_dump(mode="json"), sort_keys=False)

    def dump(self) -> dict[str, Any]:
        return self.model_dump(mode="json")

    def table(self, name: DatabaseTables) -> dict[str, BaseModel]:
        """Get the preferred table by table name."""
        return getattr(self, name.value)

    def merged_with(self, other: "LibraryDatabase") -> "LibraryDatabase":
        """User entries win over built-in ones, per table."""
        return self.model_copy(
            update={
                t.value: {**self.table(t), **other.table(t)} for t in DatabaseTables
            }
        )
