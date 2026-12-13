from pathlib import Path


class FileExtensionError(Exception):
    """If the file extension is invalid for the filetype expected."""

    def __init__(self, extension, received):
        # Call the base class constructor with the parameters it needs
        message = f"Expected file extension : {extension}. File extension received : {received}."
        super().__init__(message)


class Pdb:
    """Parse a pdb file"""

    def __init__(self, string_buffer: str):
        pass

    @classmethod
    def from_path(cls, path: Path):
        """Read from path"""

        ext = ".pdb"
        if path.suffix != ext:
            raise FileExtensionError(ext, path.suffix)

        with open(path, "r") as pdbfile:
            cls(pdbfile.read())
