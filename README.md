# `fit_em.py` – Input Files and Usage

This README describes the input files required by `fit_em.py` and how they are organized on disk.  
The script uses IMP/PMI to build and fit a multi-ring nuclear pore complex (NPC) model (NR, IR, CR rings and basket) against a Gaussian mixture model (GMM) of an EM density map.

---

## 1. Directory layout

`fit_em.py` expects a **data directory** (given with `--data_dir`) with the following structure:

```text
<data_dir>/
  fasta/
    NR_IR_CR.fasta
  pdbs/
    NR_aligned_v2.pdb
    IR_aligned_v2.pdb
    CR_aligned_v2.pdb
  gmms/
    CRIRNRBR_Transformed_C8.txt
```

In addition, the script loads a **JSON mapping file** from a fixed relative path:

```text
./data/protein_chains_NRIRCR_RBDefs.json
```

Make sure this `data` directory (containing the JSON) is present in the working directory where you run `fit_em.py`, or adjust the path in the script if you move it.

---

## 2. FASTA file – NR / IR / CR sequences

**Path in the script**

```text
<data_dir>/fasta/NR_IR_CR.fasta
```

**Purpose**

This multi‑FASTA file contains amino‑acid sequences for all NPC proteins used in the model (nuclear ring, inner ring, cytoplasmic ring and associated components).

- Each record starts with a `>` header line (e.g. `>MLP1`, `>NUP1`, `>NUP60`, `>NUP120`, `>NIC96`, etc.).
- The header names must match the molecule names used in the JSON mapping and PDB files.

**How it is used**

The script loads the sequences with:

```python
nrircr_fastafile = os.path.join(args.data_dir, "fasta/NR_IR_CR.fasta")
nrircr_seqs = IMP.pmi.topology.Sequences(nrircr_fastafile)
```

These sequences are then used to:

- Define the molecular topology for each NPC protein.
- Map residues onto the aligned PDB structures for NR, IR and CR rings.

---

## 3. JSON chain / rigid‑body mapping

**Path in the script**

```text
./data/protein_chains_NRIRCR_RBDefs.json
```

*(Note: this path is not under `--data_dir`; it is relative to the current working directory unless you change the script.)*

**Purpose**

This JSON file maps PDB chain identifiers and ring types to:

1. A **model chain ID** used inside the PMI model.
2. A **protein (molecule) name** (e.g. `NUP85`, `NUP157`, `NUP188`, `NUP120`).
3. A **rigid‑body label** (e.g. `RB_1`, `RB_2`, `RB_3`).

Each entry has the form:

```json
"pdb_chain_key": ["model_chain_id", "molecule_name", "rigid_body_name"]
```

Examples:

```json
"a_nr": ["a1", "NUP120", "RB_1"],
"l_nr": ["l1", "NUP120", "RB_1"],
"b_nr": ["b1", "NUP85", "RB_1"],
"m_nr": ["m1", "NUP85", "RB_1"],
"c_nr": ["c1", "NUP145C", "RB_1"],
"n_nr": ["n1", "NUP145C", "RB_1"],
"d_nr": ["d1", "SEC13", "RB_1"],
"o_nr": ["o1", "SEC13", "RB_1"],
"e_nr": ["e1", "SEH1", "RB_1"],
"p_nr": ["p1", "SEH1", "RB_1"]
```

Here:

- `pdb_chain_key` combines the PDB chain ID (`a`, `l`, `b`, `m`, `c`, `n`, `1`, `A`, `B`, …) with a ring label:
  - `nr` – nuclear ring
  - `ir` – inner ring
  - `cr` – cytoplasmic ring
- `model_chain_id` is the chain label used by IMP/PMI (e.g. `m1`, `a1`, `02`).
- `molecule_name` is the protein name (e.g. `NUP85`, `NUP157`, `NUP188`, `NUP120`).
- `rigid_body_name` groups molecules into rigid bodies (`RB_1`, `RB_2`, `RB_3`), which are later given rigid‑body degrees of freedom and symmetry constraints.

**How it is used**

The script calls:

```python
molchains = get_input_chains("./data/protein_chains_NRIRCR_RBDefs.json")
```

Inside `get_input_chains`, the JSON file is turned into an `OrderedDict` that is then used to:

- Decide which PDB file and chain each molecule should read coordinates from (NR, IR or CR).
- Create PMI `Molecule` objects with the correct sequence, chain ID and rigid‑body grouping.
- Build a rigid‑body dictionary (`RB_Dict`) keyed by rigid‑body name.

---

## 4. Ring PDB structures (NR / IR / CR)

**Paths in the script**

```text
<data_dir>/pdbs/NR_aligned_v2.pdb
<data_dir>/pdbs/IR_aligned_v2.pdb
<data_dir>/pdbs/CR_aligned_v2.pdb
```

**Purpose**

These PDB files provide aligned atomic structures for:

- **NR** – nuclear ring
- **IR** – inner ring
- **CR** – cytoplasmic ring

Each file contains multiple chains corresponding to different NPC proteins. The `pdb_chain_key` values from the JSON mapping specify which chain in which PDB file is used for a given protein and ring.


---

## 5. EM density GMM

**Path in the script**

```text
<data_dir>/gmms/CRIRNRBR_Transformed_C8.txt
```

**Purpose**

This file contains a **Gaussian mixture model (GMM)** representation of the EM density map for the full NPC, including CR, IR, NR and basket rings, usually already symmetrized with C8 symmetry.


---

## 6. Output directory

The script uses an **output directory** (given with `--output_dir`, default `output`) where all results are written. The replica‑exchange macro stores its results under:

```text
<output_dir>/REX/
```

Typical contents include:

- Trajectories for each replica.
- Best scoring models.
- MMCIF output (if enabled).

You can change the base directory with the `-o / --output_dir` argument.

---

## 7. Running the script

From the directory containing `fit_em.py` and the `data/` folder with the JSON mapping, you can run:

```bash
python fit_em.py   --data_dir path/to/data   --output_dir path/to/output
```

If you use the default layout:

- Place the FASTA, PDB and GMM files under `data/` as shown above.
- Ensure `data/protein_chains_NRIRCR_RBDefs.json` exists and is consistent with your PDB and FASTA files.

Then, for example:

```bash
python fit_em.py
```

will use:

- `--data_dir ./data`
- `--output_dir ./output`

and write replica‑exchange results under `./output/REX/`.

---

## 8. Summary of required input files

| File                                      | Role                                            | Where it is used                         |
|-------------------------------------------|-------------------------------------------------|------------------------------------------|
| `fasta/NR_IR_CR.fasta`                    | NPC protein sequences (NR, IR, CR, basket)      | Topology & sequence mapping              |
| `pdbs/NR_aligned_v2.pdb`                  | Nuclear ring aligned structure                  | Coordinate source for NR components      |
| `pdbs/IR_aligned_v2.pdb`                  | Inner ring aligned structure                    | Coordinate source for IR components      |
| `pdbs/CR_aligned_v2.pdb`                  | Cytoplasmic ring aligned structure              | Coordinate source for CR components      |
| `gmms/CRIRNRBR_Transformed_C8.txt`        | GMM of EM density for the entire NPC            | EM restraint / target density            |
| `data/protein_chains_NRIRCR_RBDefs.json`  | PDB chain → model chain / protein / rigid body  | Chain mapping & rigid‑body definitions   |

Ensure all of these files are present and consistent before running `fit_em.py`.
