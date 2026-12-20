# Library

The **library** command manages the molecules Ducque can build with: sugars, linkers, nucleobases,
and the compositions that combine them into a nucleotide.

Ducque reads from two libraries and merges them, with user entries taking precedence over built-in ones:

- **Ducque library**: ships with the package. Do not edit it, since updates overwrite it.
- **User library**: lives in your OS's user-data directory and is created on your first `add`.

```bash
ducque library where    # show where both libraries live
ducque library list     # list all entry keys
```

## Adding a molecule

Write a small YAML file that points to a `pdb` file of the molecule:

```yaml
entry_key: my-nucleobase        # unique key for the entry
database_type: nucleobase       # sugar | linker | nucleobase
file_path: ./my-nucleobase.pdb  # must exist
atoms_for_ops: [N9, C4, C8]     # atoms used for 3D operations; must be in the pdb
```

Sugars also need `angles` and `dihedrals` (`alpha` through `zeta`, `nu` optional).

```bash
ducque library add molecule.yml
ducque library add molecule.yml --override   # replace an existing key
```

Ducque checks the input before writing it. If it is invalid, Ducque prints what is wrong and changes nothing.

## Removing a molecule

```yaml
entry_key: my-nucleobase
database_type: nucleobase
```

```bash
ducque library remove remove.yml
```

## Templates

!!! note "Work in progress"
    `ducque template get <type>` will print a starter YAML file to fill in, so you don't have to write one from scratch.
    Available types are `add-molecule` and `construct`, but their output is still a placeholder and not yet usable as-is.
