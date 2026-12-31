# GNM – Gaussian Network Model

`gnm` builds a Gaussian Network Model (GNM) of a protein or nucleic acid from a
structure file. It computes the normal modes of the network and can write mode
shapes, predicted B-factors, cross-correlations, and the Kirchhoff (contact)
matrix.

Each residue becomes one node:

- **proteins:** the C-alpha atom (`CA`)
- **nucleic acids:** the `P`, `C4'` and `C2` atoms (three nodes per nucleotide)

Two nodes are connected if they are no more than 7.3 Å apart.

## Files

| Path        | Contents                                                    |
|-------------|-------------------------------------------------------------|
| `gnm.cpp`   | the program                                                 |
| `tnt/`      | TNT and JAMA linear-algebra headers (see [Third-party code](#third-party-code)) |
| `README.md` | this file                                                   |
| `LICENSE`   | MIT license                                                 |

No other libraries are needed. TNT/JAMA are header-only and come with the code.

## Compiling

The program needs a C++17 compiler. Run the command from the folder that
contains `gnm.cpp`.

**Linux / macOS / WSL** (g++ or clang++):

```
g++ -std=c++17 -O2 gnm.cpp -o gnm
```

**Windows, Visual Studio** (run in *Developer Command Prompt for VS*):

```
cl /std:c++17 /O2 /EHsc gnm.cpp /Fe:gnm.exe
```

**Windows, MinGW / MSYS2:**

```
g++ -std=c++17 -O2 gnm.cpp -o gnm.exe
```

Warnings that come from the `tnt/jama_*.h` files are harmless.

## Usage

```
gnm <structure file> [-s n] [-f n] [-b] [-c n] [-n] [-k] [-m] [-a <hetero atoms file>]
```

At least one option must be given. Without options the program only prints the
usage message.

### Input formats

The format is chosen from the file extension (upper or lower case):

| Extension        | Format     |
|------------------|------------|
| `.pdb`, `.ent`   | PDB        |
| `.cif`, `.mmcif` | PDBx/mmCIF |

Both formats give the same result for the same entry. For mmCIF files the
author chain names and residue numbers are used (`auth_asym_id`,
`auth_seq_id`, ...), so the labels match those in the PDB file.

### Options

| Option    | Meaning |
|-----------|---------|
| `-s n`    | write the `n` slowest (lowest frequency) modes |
| `-f n`    | write the `n` fastest (highest frequency) modes |
| `-b`      | write the predicted B-factors (mean-square fluctuations) |
| `-c n`    | write the cross-correlation matrix, built from the slowest modes: `n-1` non-zero modes (the zero mode is counted in `n`). Use `0`, or leave out `n`, to use all the modes. |
| `-n`      | write the list of nodes (index and residue) |
| `-k`      | write the Kirchhoff (contact) matrix |
| `-m`      | use all models in the file (default: first model only), see [Multiple models](#multiple-models) |
| `-a file` | use hetero atoms (ligands, cofactors) as extra nodes, see [Hetero atoms](#hetero-atoms--a) |

### Examples

```
gnm 1ubq.pdb -s 10 -b
gnm 4hhb.cif -b -n -c 20
gnm 4hhb.cif -b -a hetero.txt
```

## Output files

Files are written to the current folder. `<name>` is the input file name
without folder and extension; for example, `data/1ubq.cif` gives
`<name>` = `1ubq`.

| File                   | Option | Contents |
|------------------------|--------|----------|
| `<name>_eigen.txt`     | always | One line per mode: mode index and eigenvalue, from slowest to fastest. Mode 0 is the trivial zero mode (eigenvalue ≈ 0). |
| `<name>_slowmodes.txt` | `-s`   | One line per node: residue label, then the components of modes 1..n (mode 0 is skipped). |
| `<name>_fastmodes.txt` | `-f`   | One line per node: residue label, then the components of the `n` fastest modes, fastest first. |
| `<name>_bfactor.txt`   | `-b`   | One line per node: node index and predicted B-factor, Σ<sub>k</sub> v<sub>ik</sub>² / λ<sub>k</sub> over the non-zero modes. The values are relative (not scaled to Å²). |
| `<name>_mat.txt`       | `-c`   | N × N matrix of normalized cross-correlations, values between −1 and 1 (diagonal = 1). |
| `<name>_nodes.txt`     | `-n`   | One line per node: node index and residue label. |
| `kirkhoff.txt`         | `-k`   | The Kirchhoff matrix as `i j value` lines (1-based indices): off-diagonal contacts (value −1) first, then the diagonal (number of contacts). |

Notes:

- `kirkhoff.txt` has a fixed name that does not include `<name>`, so every run
  with `-k` overwrites it.
- Node indices in the output files start at 0, except in `kirkhoff.txt`.
- Residue labels have the form `RES C NNNNI`: residue name, chain, residue
  number and insertion code, for example `ALA A  12 `.

## Hetero atoms (-a)

The file given with `-a` lists the hetero atoms to add as nodes, one per line:
atom name, then residue name, separated by spaces. For example, to add two
atoms of each heme group:

```
NA HEM
NB HEM
```

With `-a`, the network contains:

- the `CA` atom of every amino acid (`ATOM` records), and
- every `HETATM` atom whose atom name and residue name appear in the file.

Nucleic-acid atoms (`P`, `C4'`, `C2`) are **not** used in this mode.

Metal ions and other atoms with two-letter element names work too, in both
formats (for example `FE HEM`, `ZN ZN`). Write the atom name in full, as it
appears in the file.

## Multiple models

Some files hold several models of the same structure, for example NMR
ensembles. By default only the **first model** is used. When a file has more
than one model, the program says so:

```
note: 1d3z.pdb has 10 models; only the first was used (use -m to use all models)
```

With `-m`, all models are read and put into one network, so every residue
appears once per model (for example 10 × 76 = 760 nodes for 1D3Z).

Models are recognized from `MODEL`/`ENDMDL` records in PDB files and from
`pdbx_PDB_model_num` in mmCIF files.

## Notes and limitations

- **Alternate locations:** only the first `CA` of a residue is used.
- **Compressed files** (`.gz`) are not read. Uncompress them first.
- **Size:** the full eigen-decomposition takes time and memory that grow
  quickly with the number of nodes (roughly N³ time, N² memory). About 600
  nodes take under a second; several thousand nodes can take minutes.

## Third-party code

The headers in `tnt/` (`tnt_*.h`, `jama_*.h`) are the NIST
[Template Numerical Toolkit (TNT)](https://math.nist.gov/tnt/) and its JAMA/C++
linear-algebra port. They are public domain and are included here unmodified so
the project builds without extra downloads.

## License

`gnm` is released under the [MIT License](LICENSE). The TNT/JAMA headers in
`tnt/` are public domain and are not covered by it.
