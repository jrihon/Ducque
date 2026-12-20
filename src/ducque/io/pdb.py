from pathlib import Path
from typing import Any, Self


def _extract_by_indices(sets_of_indices: list[tuple[int, int]], line: str) -> list[str]:
    """Slice substrings from a line of strings."""

    # Convert to inclusive range.
    # Pdb line start with 1-based index and include the last digit.
    # This means get to 0-based index, the last digit counts now counts exclusive
    sets_of_indices = [(x - 1, y) for (x, y) in sets_of_indices]

    # Find maximum value out of list
    max_value = max([item for sublist in sets_of_indices for item in sublist])
    if max_value > len(line):
        raise IndexError(
            f"Length of {line} : {len(line)}. Length required : {max_value}."
        )

    # Index into the string and return the various substrings
    return [line[x:y] for (x, y) in sets_of_indices]


class FileExtensionError(Exception):
    """If the file extension is invalid for the filetype expected."""

    def __init__(self, extension, received):
        # Call the base class constructor with the parameters it needs
        message = f"Expected file extension : {extension}. File extension received : {received}."
        super().__init__(message)


class PdbInput:
    """Parse a pdb file and fetch only the essentials.

    This aligns with the legacy pdb format. The list is an inclusive range.
    https://www.cgl.ucsf.edu/chimera/docs/UsersGuide/tutorials/pdbintro.html

    Clarification of the format, the various fields present :
      Record name :     line 1 - 6
      Atom number :     line 7 - 11
      Atom name :       line 13 - 16
      alternat. loc.:   line 17
      Residue name:     line 18 - 20
      Chain :           line 22
      Sequence number:  line 23 - 26
      X_coord:          line 31 - 38
      Y_coord:          line 39 - 46
      Z_coord:          line 47 - 54
      Occupancy:        line 55 - 60
      Temp. factor:     line 61 - 66
      Segment id:       line 73 - 76
      Element symbol:   line 77 - 78
      Charge:           line 79 - 80
    """

    def __init__(self, string_buffer: str):

        self.atom_names: list[str] = []

        x, y, z = [], [], []
        _sets_of_indices = [
            (13, 16),  # atom names
            (31, 38),  # x coordinates
            (39, 46),  # y coordinates
            (47, 54),  # z coordinates
        ]

        included_lines = ["ATOM", "HETATM"]
        for i, line in enumerate(string_buffer.splitlines()):
            # Skip over any record that does not start with the `included_lines`
            include_match = [line.startswith(incl) for incl in included_lines]
            if not any(include_match):
                continue

            s = _extract_by_indices(_sets_of_indices, line)
            self.atom_names.append(s[0].strip())

            try:
                x.append(float(s[1]))
                y.append(float(s[2]))
                z.append(float(s[3]))
            except TypeError as exc:
                err_msg = str(exc) + f"Float conversion error at line {i + 1}."
                raise TypeError(err_msg)

        size = len(self.atom_names)
        if size != len(set(self.atom_names)):
            raise ValueError("There are duplicated atom names in the input file.")

        # Position coordinates at origin of basis
        # TODO?: optimise with numpy
        x_center = sum(x) / size
        y_center = sum(y) / size
        z_center = sum(z) / size
        x0: list[float] = [xi - x_center for xi in x]
        y0: list[float] = [yi - y_center for yi in y]
        z0: list[float] = [zi - z_center for zi in z]

        self.coordinates: list[tuple[float, float, float]] = [
            (xi, yi, zi) for (xi, yi, zi) in zip(x0, y0, z0)
        ]

    @classmethod
    def from_path(cls, path: Path) -> Self:
        """Read from path"""

        ext = ".pdb"
        if path.suffix != ext:
            raise FileExtensionError(ext, path.suffix)

        with open(path, "r") as pdbfile:
            return cls(pdbfile.read())

    def deconstruct(self) -> dict[str, tuple[float, float, float]]:
        """
        Temporary model until we can figure out what to do with it.
        """

        return dict(zip(self.atom_names, self.coordinates))

    def to_db_object(self) -> dict[str, Any]:
        """Turn the list of atom names and coordinates into a kv-pair.

        Floats are rounded off to the third decimal, as per the pdb format.
        """

        db_object: dict[str, Any] = {}
        for an, coordinate in zip(self.atom_names, self.coordinates):
            x, y, z = coordinate
            db_object[an] = [f"{x:.3f}", f"{y:.3f}", f"{z:.3f}"]

        return db_object


class PdbOutput:
    pass
