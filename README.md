# NASolve

NASolve is a guarded command-line workflow for nucleic-acid molecular
replacement and post-MR model preparation. It discovers autoPROC/STARANISO
inputs, selects and validates an approved search model, runs Phenix Phaser with
reproducible settings, preserves modified residues and other heteroatoms, and
classifies the solution by TFZ.

The current release provides **AutoMR**, **PostMR**, a conditional
**AutoSol** branch, checkpointed **AutoRefine**, bounded **Refine Doctor**
triage, sequential campaign execution from frozen plans, and read-only
campaign provenance primitives for comparing search models, solved
checkpoints, and recipient targets without authorizing reuse. PostMR constructs
supported modified nucleotides through Coot, restores trusted parent
coordinates, can apply complete chain sequences, generates either the 5W6W
restraint stack or modification-scoped pair restraints, supplies curated or
supported local ligand dictionaries, and runs ReadySet without hydrogens. When
PostMR finds iodine, bromine, or selenium in a nucleotide, AutoSol performs guarded MR-SAD phasing
and verifies a corresponding anomalous site. AutoRefine runs Phenix quietly,
surfaces the crystallographic statistics normally shown by the GUI, and
preserves successful, review, failed, and manually imported models as
branchable checkpoints. Refine Doctor audits the frozen Free-R set, preserves
an anomalous-strength benchmark, and compares a small number of controlled
refinement branches without silently selecting one. Final structural
validation remains a user gate.

## Quick start

### Install

```bash
git clone https://github.com/vecchioni-lab/NASolve.git
cd NASolve
python3 -m venv .venv
.venv/bin/python -m pip install --upgrade pip
.venv/bin/python -m pip install -e ".[test]"
```

### Check the runtime

```bash
./nasolve check
env PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=src \
  .venv/bin/python -m pytest
```

The tracked `./nasolve` launcher resolves the checkout even when invoked
through a symbolic link, uses `.venv/bin/python`, and prepends this checkout's
`src` directory only for its child process. It therefore works in a fresh
terminal without activation and does not depend on editable-install metadata.
Set `NASOLVE_PYTHON` to an explicit interpreter path only when intentionally
using a different environment. To use the shorter `nasolve` spelling from any
directory, symlink `./nasolve` into a directory that is already on `PATH`; the
link must be recreated if the checkout moves.

For example, if `$HOME/.local/bin` is already on `PATH`:

```bash
mkdir -p "$HOME/.local/bin"
ln -s "$PWD/nasolve" "$HOME/.local/bin/nasolve"
```

`ln -s` refuses to replace an existing command. The examples in this README
use `./nasolve` and therefore assume the checkout root is the current directory.

The tracked launcher is for POSIX shells (macOS and Linux). On Windows, use the
generated virtual-environment entry point after installation:

```powershell
.\.venv\Scripts\nasolve.exe check
```

If an editable-install import needs to be bypassed on Windows, run from the
checkout with its `src` directory scoped to that PowerShell session:

```powershell
$env:PYTHONPATH = (Join-Path $PWD "src")
.\.venv\Scripts\python.exe -m nasolve check
```

`./nasolve check` discovers and validates Phenix, Coot, and NARestraints. If an
external tool is not found automatically, see [Configure external
tools](#configure-external-tools).

### Remember an active dataset or run

NASolve can remember a machine-local working target, so collaborators do not
need to change into a dataset directory or repeatedly paste a long run path:

```bash
./nasolve workspace use /absolute/path/to/dataset/AutoMR/run_004
./nasolve workspace status

./nasolve autorefine
./nasolve checkpoints list
./nasolve checkpoints use refine-001
./nasolve show
```

Explicit dataset/run arguments continue to work and always take precedence.
Creating a new AutoMR run makes that run active; one-off explicit paths passed
to later stage commands do not silently replace the active selection.
The workspace pointer is a small value in NASolve's user configuration; it
does not copy the dataset, start a background process, or consume persistent
RAM. Use `nasolve workspace clear` to remove it.

Workspace selection does not replace installation. The tracked launcher makes
activation optional for source-checkout use. See [Collaboration, workspaces, and portable
results](docs/collaboration.md) for artifact and Git guidance.

### Run AutoMR through AutoRefine

For a standard W/5W6W-frame dataset:

```bash
DATASET=/absolute/path/to/dataset
./nasolve automr "$DATASET" -W --pair F:D --execute
```

NASolve prints the new numbered run directory. If the crystal may contain a
metal ion (for example a metal-mediated base pair), search for it with MR-SAD
straight after Phaser, naming the metal(s) to look for:

```bash
RUN=/absolute/path/to/dataset/AutoMR/run_001
./nasolve autosol "$RUN" --metal AG            # several: --metal AG --metal HG
```

This runs `phenix.autosol` with the original Phaser model as the partial model
(`autosol.phasing.partpdb_rms`, default 1.0 A; change it with `--rmsd`), lets
AutoSol choose the number of sites, and does no model building. When the AutoMR
run asks for residues (a pair such as `iC:iU`, explicit mutations or
sequences), they are first built into a copy of the Phaser model exactly as
PostMR builds them (headless Coot), and that copy is AutoSol's partial model.
Heavy atoms that belong to the bases, such as the iodines of 5-iodo-dC and
5-iodo-dU, are then part of the model instead of being found as metal sites.
This needs Coot; `--original-model` searches with the Phaser model as it is.
The search needs an accepted Phaser result (TFZ >= 8.0; 7.0-7.99 with
`--allow-mr-review`); `--tfz-override` searches from a lower TFZ when nothing
else went wrong in Phaser, and records that in the search report.
The AutoMR run's own files are not changed (the search only adds its own
folder inside the run). AutoSol's
sequence is the frame `seq_base.txt` that AutoMR froze into the run (only the W
catalogue has one); otherwise the nucleotide chains of the Phaser model are
used (for example with the 3GBI frame), or give a file with `--sequence FILE`.
The report records which source was used. Each search
gets a new numbered folder inside the AutoMR run it was made from, numbered per
run:

```text
dataset/
├── AutoMR/run_001/
│   ├── Phaser/
│   └── AutoSolMetal/run_001/   # first metal search made from AutoMR/run_001
└── staraniso_alldata-unique.mtz
```

Searches made by earlier versions are in `dataset/AutoSolMetal/run_NNN`; they
stay there and still open.

Its `report.json` names the AutoMR run it came from. If AutoSol finds a site of
a requested metal, NASolve lists the nearest residues and opens Coot with the
Phaser model, AutoSol's `overall_best_ha_pdb.pdb` and the Phaser map (reopen
later with `./nasolve show dataset/AutoMR/run_001/AutoSolMetal/run_001` (a relative path is
tried from the current folder, then from the active dataset), or the latest search
that found sites with `./nasolve show "$RUN" --stage metal`; use `--no-coot` to
skip).
To keep the sites, use the **NASolve** button that NASolve adds to Coot's
toolbar in this view and choose **Merge metal sites and save** (or type
`nasolve_merge_metal_sites()` in Calculate > Scripting > Python). It merges the
sites as they currently are in Coot (delete or move unwanted ones first) into
a copy of the Phaser model and saves `mr_solution-merged.pdb` next to it in
`AutoMR/run_NNN/Phaser/` (`-2`, `-3`, ... if that name exists; nothing is
overwritten). AutoSol's relative occupancies above 1 are set to 1.00, and a
site that AutoSol placed next to a symmetry copy instead of the model is
flagged before you refine. The newest merge is selected in the run's
`report.json["metal_merge"]`, and PostMR then starts from it: the metal ion is
carried through mutation and ReadySet, and NARestraints recognises the
metal-mediated pair and writes no base-pair restraints for its two bases; each
base is still stacked on its neighbours in the strand. Each merge is kept
(`mr_solution-merged.pdb`, `-2`, `-3`, ...). To start from another model, name
it: `./nasolve postmr "$RUN" --model mr_solution-merged-2.pdb` (a file
name in the run's `Phaser/` folder, or a path). A model you saved yourself in
Coot is accepted too, with a warning: PostMR records its checksum, compares it
with the Phaser model residue by residue, and warns again when anything other
than the merged metals and the planned mutations differs. Without `--model`, a merge whose file was
changed after merging stops PostMR. PostMR prints which model it used and the
other recorded merges, and records how it was chosen (`metal_merge.selected_by`). Use `./nasolve postmr "$RUN" --original-model` to start from the plain
Phaser model instead. Merge before running PostMR; a run that already has
PostMR keeps it. Finding no site is a normal result and usually means the ion
is not incorporated. Nothing is merged unless you choose to, and the run's
stage and status do not change, so continue with PostMR either way:

```bash
./nasolve postmr "$RUN"
```

If PostMR reports an anomalous heavy-atom candidate, run the conditional
MR-SAD layer:

```bash
./nasolve autosol "$RUN"
```

AutoSol is not run for ordinary structures without a nucleotide-bound iodine,
bromine, or selenium atom.

Run the first five-cycle refinement and inspect its checkpoint history:

```bash
./nasolve autorefine "$RUN"
./nasolve checkpoints list "$RUN"
```

Checkpoint listing is read-only. Before the registry has been initialized, it
shows the validated PostMR root without creating files. AutoRefine prints an
exact `show RUN --checkpoint ID` command when the same view resolver used by
`show` can resolve that checkpoint's model and maps, so you can inspect an
unselected result without changing the current checkpoint. If resolution fails,
it reports the reason and directs you to the log and report instead.

NASolve also has a read-only checkpoint-candidate descriptor primitive for
future campaign reasoning. It verifies one checkpoint's lineage, model checksum,
literal polymer inventory, source-observation provenance, frozen chemistry and
complete sequence-family target when available. The checkpoint model is compared
afresh with that frozen target rather than assumed to match because of ancestry.
This descriptor does **not** select, export or reuse the checkpoint. Existing
checkpoint `usable`/`REVIEW`/`SUCCESS` state is reported as local lineage
state only; cross-dataset donor eligibility remains unset.

If a structurally sound result remains under review—for example, because a
small test set gives `Rwork >= Rfree`—run the bounded triage layer:

```bash
./nasolve refine-doctor "$RUN"
```

Refine Doctor never regenerates Free-R flags. Its engine preserves the current
checkpoint; the interactive CLI changes it only when you explicitly select one.
It requires an available, valid Free-R audit, tries eligible sibling branches
in declared order, and stops at the first numerical pass or a technical error.
The ordinary mean-data path includes grouped-B, eligible individual-ADP,
coordinate-only and B-only recipes. Anomalous data use explicit calculated
scattering values and an optional f''-only trial, calculated at the
wavelength in the MTZ header (an AutoSol record is the fallback when the header
has none). Existing anomalous benchmarks remain in the report.
The default limit is five trials of three macrocycles each; `--max-trials` and
`--cycles` each accept 1-10.

An unresolved inversion remains `REFINE_DOCTOR_REVIEW` (exit 2). Doctor prints
the lowest-Rfree usable candidate for inspection without declaring statistical
superiority or offering to select an unpassed candidate. A numerical pass may
be selected through the interactive `[y/N/i]` prompt. Type `i` and press Enter
to open the recommended model and maps in Coot. The terminal asks again while
Coot remains open: return to enter `y` to select or `n` (or just Enter) to finish
with the current checkpoint unchanged. An inspection-launch error also returns
to the prompt. Every report records attempted/skipped recipes and stopping
reasons. The durable Doctor contract is described in
[the architecture](docs/architecture.md), with campaign-level follow-up in
[the campaign design](docs/campaigns.md). A candidate can be opened without
changing the current pointer:

```bash
./nasolve show "$RUN" --checkpoint refine-005
```

A numerically successful result becomes current. Repeating `autorefine` then
starts from that improved model, while `--from` creates a deliberate branch:

```bash
./nasolve autorefine "$RUN"
./nasolve autorefine "$RUN" --from refine-001
```

To start a round from a model of your own, for example one edited in Coot,
give `--model FILE` (a PDB). The round still continues the checkpoint you
start from (`--from`, or the current one): its data, phases and restraints are
used, and it is the round's parent; only the starting coordinates are yours.
NASolve checks the file like any starting model (the requested residues, the
phosphate policy, `--coordination` donors), copies it to
`AutoRefine/round_NNN/start_model.pdb`, gives phenix.refine the copy and
records the original path and checksum; the original file is not changed.

```bash
./nasolve autorefine "$RUN" --from refine-002 --model "edited.pdb"
```

To keep an atom where it is for a round, typically a heavy atom whose
position you trust, give `--fix-xyz CHAIN:RESID[/ATOM]` (repeatable). Without
an atom name it means the residue's only atom (e.g. `B:101`) or, for a residue
with several, all of them: `--fix-xyz A:12 --fix-xyz B:4` keeps that base pair
in place (the round then reports its largest shift). It is left
out of coordinate refinement (`refine.sites.individual = all and not (...)`);
its occupancy, B and anomalous terms are still refined, and restraints to it
(e.g. `--coordination`) move the other atoms instead. NASolve compares its
coordinates before and after; if it moved (more than 0.002 A) the round is
for review. It applies to that round only: give it again for the next one.

```bash
./nasolve autorefine "$RUN" --fix-xyz B:101
./nasolve autorefine "$RUN" --fix-xyz A:12 --fix-xyz B:4
```

A `--restraints` PHIL file that does not parse (e.g. a missing closing
brace) is refused, since phenix.refine would skip it; and if phenix.refine
still lists any file under "Files not used by program" in its log, the
round is for review and the message names the file.

**Restraints are inherited along a branch.** A round uses every restraint
file of the checkpoint it starts from: PostMR's (NARestraints pairs and
stacking, linked phosphate, ReadySet supplement, curated dictionaries) and
every `--restraints` and `--coordination` file added in earlier rounds on the
way to that checkpoint, so you give each of them once. Rounds on other
branches add nothing. An inherited restraint cannot be removed; start from an
earlier checkpoint that does not have it. A model imported with `checkpoints
add` (or given with `--model`) keeps the restraints of its parent checkpoint.
Per-round settings (`--cycles`, `--geometry` without `--coordination`) are not
inherited, and the anomalous groups are written afresh for each round.

To add restraints PostMR did not make, give them with `--restraints FILE`
(repeatable): a PHIL file (`.eff`, `.phil`, `.params`), for example a
secondary-structure `.eff`, or a CIF dictionary (`.cif`). Each file is copied
into `AutoRefine/round_NNN/extra_restraints/`; phenix.refine gets the copy, the
checkpoint records it with its checksum, and later rounds from that checkpoint
keep it, so it is given once. A file whose contents are already in the
checkpoint's restraints is refused. Putting a file into `PostMR/Restraints`
by hand does nothing: AutoRefine uses only the restraints PostMR recorded.

```bash
./nasolve autorefine "$RUN" --restraints secondary_structure.eff
```

To restrain a heavy-atom site to its binding partners, give
`--coordination METAL=DONOR,DONOR` (repeatable, one per metal): the metal as
`CHAIN:RESID` (add `/ATOM` if its residue has more than one atom) and each
donor atom as `CHAIN:RESID/ATOM`. NASolve writes phenix.refine
`geometry_restraints.edits` to `AutoRefine/round_NNN/metal_coordination.eff`:

| Restraint | Ideal | Sigma |
|---|---|---|
| Ag-O bond | 2.5 A | 0.2 A |
| Ag-N bond | 2.3 A | 0.2 A |
| Hg-O bond | 2.1 A | 0.2 A |
| Hg-N bond | 2.1 A | 0.2 A |
| two donors (linear): angle donor-donor-metal, vertex at the first donor | 0 deg | 3 deg |
| `--geometry sqp` (square planar, four donors): each angle donor-metal-donor between donors listed next to each other, and the last with the first | 90 deg | 6 deg |
| `--geometry sqp`: planarity of the metal and its four donors | one plane | 0.2 A |

The 0-degree angle is not a physical angle; it keeps the metal on the line
through the two donors. With three or more donors there is no angle
restraint unless `--geometry` names a preset (2026-11-24). For now there is
one, `sqp` (square planar): give the four donors in order around the square,
so that each is next to the one before; NASolve restrains the four angles
between neighbours (D1-M-D2, D2-M-D3, D3-M-D4, D4-M-D1) to 90 degrees and
leaves the pairs across the square alone, and adds a planarity restraint over
the metal and its four donors (sigma 0.2 A, chosen to match the bond sigma;
about what 6 degrees is at a 2.4 A bond). It warns when two donors listed
next to each other are more than 135 degrees apart in the model (probably
across the square). A bare `--geometry sqp` applies to the only
`--coordination`; with several, name the metal (`--geometry B:101=sqp`).
These are the lab's values for now (2026-11-23); another metal or
donor element is refused until it is in the table
(`nasolve.metal_coordination.COORDINATION_LENGTHS`). NASolve checks every atom
in the round's starting model, prints the current distances and angle, warns
about a donor far from its metal, and records the sites in the round report
and checkpoint; later rounds from that checkpoint keep the restraints, and
restraining the same metal again is refused. `--coordination B:101=drop`
removes a metal's inherited coordination (its geometry included) from that
round on and keeps every other restraint; given with a new specification for
the same metal in one command, it replaces it.

```bash
./nasolve autorefine "$RUN" --coordination "B:101=B:4/N2T,A:12/O4"
./nasolve autorefine "$RUN" --coordination "B:101=B:4/O4,A:12/N4T,B:3/O6,A:11/O4" --geometry sqp
./nasolve autorefine "$RUN" --coordination B:101=drop
./nasolve autorefine "$RUN" --coordination B:101=drop --coordination "B:101=B:4/N2T,A:12/O4"
```

Name a round as it is made with `--name`; the folder stays `round_NNN`, and the
name works wherever a checkpoint ID does (`--from`, `show --checkpoint`,
`checkpoints use`) and appears in `checkpoints list`:

```bash
./nasolve autorefine "$RUN" --name "Ag sqp" --coordination "B:101=B:4/O4,A:12/N4T,B:3/O6,A:11/O4" --geometry sqp
./nasolve autorefine "$RUN" --from "Ag sqp"
./nasolve show "$RUN" --checkpoint "Ag sqp"
```

Names may contain letters, numbers, spaces, `.`, `_` and `-`, must be new, and
must not look like a checkpoint ID (`refine-006`, `postmr`).

Bookmark, select, or import a manually corrected model with:

```bash
./nasolve checkpoints add "$RUN" --name "clean first refine"
./nasolve checkpoints use "$RUN" refine-001
./nasolve checkpoints add "$RUN" \
  --model /absolute/path/to/manually_fixed.pdb \
  --name "fixed ligand"
```

For a nonstandard dataset containing one search-model PDB, omit the frame and
pair options:

```bash
./nasolve automr "$DATASET" --execute
```

Useful opt-in variants are:

```bash
# Mirror the selected D/L nucleic-acid search model before Phaser.
./nasolve automr "$DATASET" --mirror --execute

# Restrain only guessed base pairs containing a modified nucleotide.
./nasolve postmr "$RUN" --modified-pairs-only
```

PostMR on a nonstandard run (no frame) runs NARestraints by default: its
guesser finds the base pairs in the model and PostMR restrains every one of
them, plus stacking, with NARestraints' own defaults (canonical pairs only;
metal-mediated pairs are found by element and left unrestrained, as are their
bases' stacking). The pairs go to `PostMR/Restraints/guessed_pairs.txt`, the
restraints to `narestraints_guessed_pairs.phil`, which AutoRefine uses; the
terminal and `postmr.log` say how many pairs were restrained. A modified
residue is guessed as its NARestraints label (DYI as C34), so check pairs
involving it. `--no-narestraints` skips this. Runs with a frame keep the frame's
pair file and secondary-structure restraints.

### Inspect the prepared model in Coot

Open the selected current checkpoint in the active workspace, an explicit run,
or the highest numbered run in a dataset:

```bash
./nasolve show
./nasolve show "$RUN"
./nasolve show last "$DATASET"
./nasolve show "$RUN" --stage autosol
./nasolve show "$RUN" --checkpoint refine-005
```

While an AutoRefine round is running, watch it from a second terminal:

```bash
./nasolve show "$RUN" --live
```

This opens the round's newest snapshot (model, 2mFo-DFc and mFo-DFc maps)
beside the model it started from. phenix.refine saves a snapshot when it starts
refining, after every macro-cycle and at the end; AutoRefine prints R-work and
R-free for each and writes them to `round_NNN/live/`. In Coot, **NASolve live >
Load latest snapshot** swaps in the newest one, keeping your contour levels and
view. Snapshots have no anomalous map; open the finished round with plain
`show` for that. Without a running round, `--live` shows the last round that
saved snapshots. The snapshots use the hook Phenix's own GUI uses
(`PHENIX_GUI_ENVIRONMENT`); if phenix.python is missing, the round runs as
before without them.

The current checkpoint wins over newer unselected refinement attempts. Without
a checkpoint registry, NASolve chooses an accepted AutoSol view with a usable
density map, completed PostMR, or Phaser. Explicit `--stage` and `--checkpoint`
options leave the selection unchanged. The console identifies the run, model,
checkpoint, and map source.

AutoMR shows the Phaser model and map. PostMR shows the ReadySet model and its
ligand dictionaries, using accepted AutoSol density when available and the
Phaser map otherwise. AutoSol shows the prepared ReadySet model with its
dictionaries, the density-modified map, and a separate heavy-atom overlay.
AutoRefine shows the selected model, its map coefficients, and frozen
dictionaries. An imported manual checkpoint can inherit an ancestor's map only
when its observation data match; the output labels this map as not recalculated
for the manual model. Missing or corrupt declared maps produce an error.

If the selected MTZ contains `ANOM` with `PANOM` (phenix.refine) or `PHANOM`
(phenix.maps), `show` also opens it as an ordinary (not difference) map named
**Anomalous**, in gold, contoured at **3 sigma**. If Phenix wrote separate map and
refinement MTZ files, it also checks the refinement MTZ recorded for that same
checkpoint. Availability depends on the columns, so fixed-scattering and
refined-anomalous results both work; a mean-only result without this pair opens
its usual maps. This also works from Refine Doctor's `i` inspection option.
The usual maps and their refinement/scroll controls are preserved. Coot's log
records whether the extra map was loaded, already open, absent, or failed.

Coot histories and backups stay under `RUN/CootGUI/STAGE/`, with a separate
checkpoint subdirectory when one is selected.

A manual PostMR launch using the MR map is:

```bash
RUN=/absolute/path/to/dataset/AutoMR/run_001
mkdir -p "$RUN/PostMR/CootGUI"
(cd "$RUN/PostMR/CootGUI" && coot \
  --pdb "$RUN/PostMR/Model/readyset_model.pdb" \
  --dictionary "$RUN/PostMR/Restraints/curated_ligands.cif" \
  --auto "$RUN/Phaser/mr_solution.mtz")
```

Omit `--dictionary .../curated_ligands.cif` when the run contains no curated
components. The commands above are the complete normal workflow; the remaining
sections document inputs, decisions, safeguards, and outputs.

## What AutoMR does

For each dataset, AutoMR:

1. locates the reflection MTZ and, when present, the `Data_1*.cif` and
   `summary.html` files;
2. chooses a standard 5W6W/3GBI search model or validates a user-supplied PDB;
3. optionally mirrors the selected model through NARestraints, then checks the
   exact model that Phaser will use, including modified nucleotides written as
   `HETATM`;
4. checks H3/R3 symmetry for standard-frame runs;
5. freezes the effective inputs in a new, numbered run directory, including a
   checksummed standard-frame sequence snapshot when available;
6. optionally runs Phenix Phaser with one explicit ensemble and preserved
   heteroatoms; and
7. reports the best TFZ and retains both the raw and selected MR outputs.

NASolve does not edit the original dataset or search model.

## Backbone and terminal-phosphate chemistry

NASolve treats ordinary DNA/RNA-like backbones as standard phosphodiesters. A requested 5'-terminal phosphate is a complete P/OP1/OP2/OP3 group; PostMR preserves a complete group, completes a missing OP3 when P/OP1/OP2 are present, or seeds the whole group from O5'-C5' when the phosphate is absent. New input files may use `five_prime_phosphate_sites`; the historical `allow_op3_sites` name remains readable for old frozen runs.

Unsupported backbone chemistry is never guessed. Mark a site explicitly in `nasolve.txt` and opt into the experimental passthrough only when you intend to inspect the result yourself:

```ini
[automr]
allow_unreviewed_backbone = true

[backbones]
A:12 = experimental_passthrough
```

Passthrough suppresses only NASolve's standard phosphate-linkage rules at the listed site. It does not disable pairing/stacking elsewhere and does not invent custom bonds. The run stays visibly unreviewed. After a successful interactive AutoRefine, NASolve immediately offers to show the flagged result in Coot and then separately asks whether the chemistry was reviewed. You can defer that inspection and later run `./nasolve backbone-review RUN`. Confirmation records a portable reference plus the inspected model hash but never erases passthrough provenance.

Reviewed arbitrary GNA/PNA/TNA linkage recipes and 3'-terminal phosphate construction are intentionally deferred until we have real validated examples. If you need one, contact the developers with the intended atom connections and deletions so it can become a reviewed recipe rather than a guess. See [Backbone chemistry](docs/backbone-chemistry.md), the [machine-readable schema](docs/backbone-chemistry.schema.json), and the [human recipe example](docs/backbone-recipe-example.txt).

## Requirements

- Python 3.10 or newer
- Git
- A working Phenix installation containing `phenix.phaser`,
  `phenix.mtz.dump`, `phenix.ready_set`, and `phenix.refine`; the conditional
  heavy-atom branch additionally requires `phenix.autosol`
- Coot with embedded Python when a supported base construction is needed
- [NARestraints](https://github.com/vecchioni-lab/NARestraints), installed
  automatically as a NASolve dependency

Phenix is an external dependency and is not distributed with NASolve.

## Installation

Clone the repository and install it in an isolated Python environment:

```bash
git clone https://github.com/vecchioni-lab/NASolve.git
cd NASolve
python3 -m venv .venv
.venv/bin/python -m pip install --upgrade pip
.venv/bin/python -m pip install -e .
```

If you prefer Conda, create an environment in the repository instead:

```bash
conda create -p .venv python=3.12
.venv/bin/python -m pip install -e .
```

For development and testing, install the test dependencies:

```bash
.venv/bin/python -m pip install -e ".[test]"
env PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=src \
  .venv/bin/python -m pytest
```

Use `./nasolve` for source-checkout commands. Unlike the generated editable
entry point, the tracked launcher does not require virtual-environment
activation or a working `.pth` file. An optional symbolic link to `./nasolve`
may provide the shorter `nasolve` spelling from other directories on macOS and
Linux. Windows users should use `.\.venv\Scripts\nasolve.exe` or the documented
PowerShell `PYTHONPATH` fallback.

## Configure external tools

Begin with:

```bash
./nasolve check
```

NASolve checks the current `PATH`, any saved configuration, and standard
installation locations. On macOS it searches locations such as
`/Applications/phenix-*`; equivalent standard locations are checked on Linux
and Windows. A discovered installation is validated and remembered for later
runs.

If automatic discovery fails, configure Phenix once using its installation
directory, `phenix_env.sh`, or one of its executables:

```bash
./nasolve configure phenix /path/to/phenix/phenix_env.sh
```

The saved path is revalidated at startup, so moving or replacing Phenix does
not silently leave NASolve using a stale installation.

For a one-run override, place the global option before the subcommand:

```bash
./nasolve --phenix-root /path/to/phenix automr DATASET --execute
```

The environment variable `NASOLVE_PHENIX_ROOT` provides another override.

Coot is discovered independently from the current `PATH`, saved
configuration, and standard platform locations. Configure it explicitly when
needed with:

```bash
./nasolve configure coot /path/to/coot
```

## Repository layout

When NASolve is used from a source checkout, the repository is organized as:

```text
NASolve/
├── nasolve            source-checkout launcher
├── MR_frames/
│   ├── 5W6W/          approved W-frame search models
│   └── 3GBI/          approved 3GBI-frame search models
├── examples/          optional test datasets
├── src/nasolve/       application source
├── tests/             automated tests
├── docs/              design and architecture notes
├── pyproject.toml     package and dependency definition
└── README.md
```

User datasets may live anywhere. They do not need to be copied into
`examples/` or into the repository.

An approved standard-frame directory may supply `seq_base.txt`; AutoMR freezes
that sequence source into the run when present. A nonstandard run can instead
use complete sequences recorded in its frozen plan. AutoSol uses the selected
sequence only as phasing input, never for model building, because NASolve
disables every AutoBuild path.

## Choosing a run type

| | Standard frame | Nonstandard model |
| --- | --- | --- |
| Search model | Catalogue by default; explicit dataset/frame-catalogue override allowed | Supplied in the dataset |
| Required request | Frame plus ordered pair | One PDB, found or named |
| Space-group rule | H3/R3; P1 only through the explicit shunt | No standard-frame symmetry gate |
| Standard-site change | Exact catalogue pair, fallback mutation, or conservative target application for a forced model | Use explicit mutation sites |
| Complete sequence | May be introduced by a future frame preset | Chain-labelled sequence file or inline chains |
| Optional mirror | `--mirror` on the selected/forced standard model | `--mirror` on the selected dataset model |
| Typical command | `nasolve automr DATASET -W --pair E:G --execute` | `nasolve automr DATASET --execute` |

Both routes use the same dataset discovery, model assessment, frozen run
records, Phaser execution, heteroatom preservation, and TFZ gates.

## Dataset layout

AutoMR works on one dataset directory at a time. A typical standard-frame
dataset is:

```text
my_dataset/
├── Data_1_autoPROC_STARANISO_all.cif
├── staraniso_alldata-unique.mtz
└── summary.html
```

The filenames do not have to match this example exactly:

- NASolve prefers the single top-level MTZ whose punctuation-insensitive name
  contains both `staraniso` and `alldata`. If none has that name, the only
  top-level MTZ is accepted.
- The metadata file `Data_1*.cif` is optional; if present there must be only
  one, matched without regard to case or punctuation.
- The autoPROC summary `summary.html` is optional; if present there must be
  only one.

The MTZ header is the source of the space group and the X-ray wavelength.
`Data_1*.cif` and `summary.html` are cross-checks: when a dataset has them they
must agree with the MTZ, and when it does not (for example an older autoPROC
run that left only the MTZ files and `report.pdf`) NASolve works from the MTZ
alone. Other files such as autoPROC report PDFs are ignored. Ambiguous or
missing required inputs stop the run instead of choosing a file silently.

For a nonstandard run, add a good MR model in PDB format:

```text
my_dataset/
├── Data_1_autoPROC_STARANISO_all.cif
├── staraniso_alldata-unique.mtz
├── summary.html
└── search_model.pdb
```

If there is exactly one top-level PDB, NASolve finds it automatically. If the
directory contains more than one PDB, select the intended model in
`nasolve.txt`.

## Quick start: standard frames

Standard mode uses the approved search-model catalogues in `MR_frames/5W6W`
and `MR_frames/3GBI`. `W` is the short name for the 5W6W frame.

Prepare and inspect a 5W6W run without launching Phaser:

```bash
./nasolve automr my_dataset -W --pair E:G
```

Run Phaser after the same guarded preflight:

```bash
./nasolve automr my_dataset -W --pair E:G --execute
```

Add `--show` to open Phaser's model and map in Coot when the run finishes:

```bash
./nasolve automr my_dataset -W --pair E:G --execute --show
```

To open the Phaser result of any earlier run:

```bash
./nasolve show my_dataset/AutoMR/run_003 --stage automr
```

Use the 3GBI frame with:

```bash
./nasolve automr my_dataset -3GBI --pair C:C --execute
```

The pair is ordered: `E:G` and `G:E` are different catalogue requests. AutoMR
resolves both aliases to ligand codes, searches for an exact
`FIRST_SECOND.pdb` model, and otherwise uses the frame's designated fallback:

| Frame | Catalogue | Fallback model |
| --- | --- | --- |
| `W` / `5W6W` | `MR_frames/5W6W/` | `C_G.pdb` |
| `3GBI` | `MR_frames/3GBI/` | `C_C.pdb` |

An exact catalogue model can proceed directly to MR. A fallback model can also
be used, but the requested standard-site changes are recorded as a required
post-MR mutation plan.

For a deliberate validation or unusual dataset, force one exact PDB while
retaining the standard frame's symmetry, chemistry, sequence-family and PostMR
rules:

```bash
./nasolve automr my_dataset -W --pair A:T \
  --model 5W6W_noPO4.pdb --execute
```

In standard mode the selector is resolved only from the dataset directory and
the selected frame catalogue. If both contain the same selector NASolve stops
as ambiguous; escaping/absolute paths are rejected. A forced model is never
declared an exact pair match from its filename. NASolve records the provider and
model checksum, verifies required standard PostMR sites such as W A:12/B:4, and
lets the ordinary PostMR target decide what identity changes are actually needed.
The W catalogue remains the source of frame context such as `seq_base.txt`.

The same selector can be written in `nasolve.txt`:

```ini
[automr]
mode = standard
frame = W
pair = A:T
model = 5W6W_noPO4.pdb
```

If the catalogue is stored elsewhere, use either:

```bash
./nasolve automr my_dataset -W --pair E:G --frames-dir /path/to/MR_frames
```

or set `NASOLVE_MR_FRAMES`.

### Standard-frame symmetry rule

The W and 3GBI recipes are intended for H3/R3 data. NASolve takes the space
group from the MTZ header (`phenix.mtz.dump`: the stored symbol and the
symmetry matrices) and, when the files are present, compares it with:

- every explicit space-group entry in `Data_1*.cif`; and
- the final `Spacegroup name` entry in `summary.html`.

The run report lists the sources that were compared
(`symmetry.evidence.compared_sources`).

`H 3`, `H3`, `R 3`, `R3`, and `R 3 :H` are treated as equivalent and use one
MR copy. The exact MTZ symbol is retained in the report so its notation can be
restored in the final structure-solution layer.

Standard-frame P1 data are blocked by default. An expert may explicitly enable
the discouraged three-copy shunt:

```bash
./nasolve automr my_dataset -W --pair E:G --allow-p1-standard --execute
```

This creates a prominent red flag in the run report. Other space groups, or a
real disagreement between the authoritative inputs, stop a standard run.
Nonstandard mode does not apply the H3/R3 gate.

## Quick start: nonstandard models

When a dataset contains exactly one top-level PDB and no standard frame is
requested, AutoMR uses nonstandard mode automatically:

```bash
./nasolve automr my_dataset
./nasolve automr my_dataset --execute
```

The first command performs preflight only. The second creates a new run and
executes Phaser.

Nonstandard models should already be suitable search models. AutoMR never
changes their sequence before MR; it freezes the requested chain sequences so
PostMR can mutate the accepted Phaser solution through Coot.

To solve the opposite D/L hand, mirror the selected search model before MR:

```bash
./nasolve automr my_dataset --mirror --execute
```

NARestraints performs the coordinate and canonical residue/atom-name
transformation. NASolve retains the untouched source as
`Model/source_model.pdb`, assesses and checksums the mirrored
`Model/input_model.pdb`, and gives only the latter to Phaser. A mirrored run
with a required PostMR base change stops until the guarded
unmirror/Coot/remirror path is implemented; this prevents an L model from
silently receiving D-DNA chemistry.

## The `nasolve.txt` input file

If `nasolve.txt` is absent, AutoMR generates a minimal file in the dataset so
the run can be repeated without reconstructing the command. It records user
intent; resolved paths, checksums, Phenix details, model statistics, and scores
belong in the numbered run report.

A standard input file is:

```ini
[automr]
mode = standard
frame = W
pair = E:G
```

The equivalent command is:

```bash
./nasolve automr my_dataset --execute
```

A nonstandard input file may name a dataset-relative model, a chain-labelled
sequence file, and later site-specific changes:

```ini
[automr]
mode = nonstandard
model = search_model.pdb
sequence_file = construct.fasta
mirror = false

[mutations]
A:8 = 5IU
B:8 = DT
```

The sequence file may use chain-labelled FASTA:

```text
>A
GCGTACGT
>B
ACGTACGC
```

or `CHAIN = SEQUENCE` lines. Inline `[sequences]` entries remain supported as
an alternative; a run cannot use both forms.

Sequence chain names must occur in the model, and each sequence length must
match the model's polymer-residue count for that chain. Mutation sites use
`CHAIN:RESID` and must exist in the model. Modified nucleotides written as
`HETATM` count toward the chain length when their residue code occurs in the
NARestraints library.

Sequences and mutations are validated and frozen in the numbered run. PostMR
applies the complete sequence first, the standard pair second, and explicit
mutation sites last. Thus an explicit modified nucleotide can intentionally
override the ordinary base specified by the chain sequence.

Command-line frame and pair options override values from `nasolve.txt`; the
effective configuration is always frozen in the new run directory. Use
`--config PATH` to read a different input file.

### Phaser data: amplitudes or intensities

NASolve always tells Phaser which data to use: `F` (merged amplitudes, the
default) or `I` (merged intensities, as the Phenix GUI uses). Choose it for a
dataset in `[automr]`:

```ini
[automr]
phaser_data = I
```

or for one run with `-I` (intensities) or `-F` (amplitudes):

```bash
./nasolve automr my_dataset -W --pair F:T -I --execute
```

`--phaser-data I` / `--phaser-data F` is the long form.

The preflight reads the MTZ column types with `phenix.mtz.dump` and selects
the matching merged columns with their sigma (`F,SIGF` or `IMEAN,SIGIMEAN` in
STARANISO files); it stops if the file has none. The choice is written to the
run's `nasolve.input.txt`, the labels to `report.json["phaser_data"]` and as
`labin` in `Phaser/phaser.eff`. Phaser's own `LABIN` line is recorded after
the run, and a run whose Phaser log reports the other kind of data fails.
Campaigns always use `F` for now.

## Residue aliases

Aliases are case-sensitive. DNA and RNA tokens are deliberately distinct.
Any literal ligand code present in NARestraints may also be used directly.

| Token | Ligand code | Token | Ligand code |
| --- | --- | --- | --- |
| `D` | `1AP` | `rA` | `A` |
| `T` | `DT` | `rC` | `C` |
| `C` | `DC` | `rU` | `U` |
| `G` | `DG` | `rG` | `G` |
| `A` | `DA` | `rB` | `IG` |
| `U` | `DU` | `rP` | `50L` |
| `F` | `DF` | `rZ` | `50N` |
| `E` | `DE` | `rI` | `I` |
| `Q` | `S6G` |  |  |
| `iC` | `C38` |  |  |
| `iU` | `5IU` |  |  |
| `B` | `IGU` |  |  |
| `P` | `DP` |  |  |
| `Z` | `DZ` |  |  |
| `I` | `DI` |  |  |
| `X` | `DX` |  |  |
| `K` | `CGY` |  |  |

`DE` and `DF` are deliberate three-character compatibility labels used by the
laboratory PDB/refinement workflow. `DF` records the official five-character
CCD identity `A1AAZ` for final mmCIF deposition; `1AP` is already an official
CCD code. `C38` and `5IU` are the official DNA-linking components for iodo-dC
and iodo-dU. Component identities are written to the PostMR report.

`DYI` is the laboratory label for O4-triazolyl-dU (the suppliers' name for the
convertible nucleoside 4-(1,2,4-triazol-1-yl)pyrimidin-2-one 2'-deoxyriboside).
It is not a CCD component, so a deposition needs a new code. It has no alias;
use the code itself, for example `--pair DYI:G`. Its ring has dC's bonding, so
its parent is `DC` and the triazole's N1 is named `N4` (ring atoms `N2T`, `C3T`,
`N4T`, `C5T`). Its packaged `DYI.cif` is a reviewed restraint dictionary built
by `scripts/build_dyi_dictionary.py` from the CCP4 Monomer Library AceDRG
entries for `DC` (every shared atom, unchanged) and `TZF`
(4-(1,2,4-triazol-1-yl)phenol: the triazole ring), with C4-N4 1.411 +/- 0.015 A.
Each ring has its own plane, and rotation about the central C4-N4 bond is not
restrained (no torsion about it, no plane across it), since that bond is free
to rotate. Like `1AP`'s, it is used for refinement in place of ReadySet's. ReadySet
(Phenix 2.2.1 eLBOW) reads one component from each supplied dictionary file,
so NASolve gives it one file per curated residue. (Before 2026-11-19 it gave
one combined file: ReadySet then used only the first residue's dictionary,
fetched the CCD entry or built "from scratch" restraints for the others, as
for `DE` beside `1AP`, and crashed for `DYI` beside `DU`.) The wwPDB CCD now
has its own `DYI`, an unrelated molybdopterin (released 2026), so a tool that
looks `DYI` up in the CCD instead of using NASolve's dictionary gets the wrong
molecule; wwPDB keeps `01`-`99`, `DRG`, `INH` and `LIG` free for such
laboratory ligands. A DYI that is already in the search
model must use these atom names: PostMR checks every curated residue it keeps
from the starting model (names, and the dictionary's bonds) before it starts,
because ReadySet crashes on mismatched names. NARestraints sees `DYI` as `C34` (N4-methyl-dC), an
N4-substituted dC with the same base-atom names. If DYI pairs with a base
without a metal between them, NARestraints restrains that pair like an
N4-substituted dC, with an N4 hydrogen bond; the triazole N4 carries no
hydrogen, so check such restraints. Metal-bridged pairs are found by element
and are never restrained.

## Optional sequence-family reference

A fresh standalone run can explicitly select the reviewed W sequence baseline
with `[automr] sequence_reference = w-metal-scaffold`. This does not change W's
default recipe, imply metal-pair chemistry, or edit the MR search coordinates.
It freezes the complete intended residue target for PostMR, with dataset
sequence and explicit site-chemistry overrides retained. The same field accepts
an explicit dataset-relative reference JSON. See
[sequence-family target assembly](docs/sequence-family-targets.md) for the
schema, precedence and validation boundary. Campaign planning accepts the same
explicit per-dataset selector and freezes the exact reference bytes into the
campaign resource store before execution. A root `nasolve-campaign.toml` can
also bind datasets explicitly into named W-family sequence threads whose shared
sequence/site overlays are inherited before dataset-specific overrides. Thread
membership changes target intent only: it does not select or reuse MR models.

A sequence-family target can be combined with an explicit standard-model
provider. This is the intended validation path for the tracked original
`5W6W_noPO4.pdb`: the original scaffold coordinates enter Phaser unchanged,
while the frozen W-family target records the post-MR sequence delta and the W
recipe independently retains D:1 terminal-phosphate intent.

An explicitly named model may also declare a stable provider-side family with
`model_family = FAMILY_ID` in `[automr]`. The declaration is bound to that
exact `model = ...` selector and is copied into provider provenance; it cannot
silently follow a different command-line model override. NASolve does not infer
this value from the frame, filename, sequence thread, residue similarity, or
target reference.

When a complete explicit residue target is available, AutoMR also freezes
`Model/search_model_comparison.json`. This descriptive record captures the
literal model chain/residue inventory, missing or unexpected target sites, exact
identity mismatches, and the target layer responsible for each mismatch.
`expected_postmr_correction = true` means only that the frozen target differs
at that site; the comparison does not claim that a mutation route, dictionary,
MR-model compatibility rule, or cross-dataset reuse policy has been validated.
Runs without a complete explicit target do not invent this comparison from
filenames or unlabeled frame sequence files.

Every fresh AutoMR run also freezes
`Model/model_compatibility_facts.json`. This fact sheet joins existing provider,
model, target, symmetry and chemistry provenance into named dimensions such as
frame identity, candidate chain/site inventory, residue identity, mirror-transform
state, terminal/backbone intent and symmetry/copy number. Relations are
descriptive (`SAME`, `DIFFERENT`, `PARTIAL`, `UNKNOWN`) and are never
collapsed into a score or overall verdict. When both an explicit provider
`model_family` and a complete target reference are present, the construct-family
dimension reports their literal identifier relation as `SAME` or `DIFFERENT`;
missing declarations remain `UNKNOWN`. This is still not a reuse decision.
Absolute D/L chirality is currently unknown even when `mirror` is false;
NASolve records only whether it applied the explicit mirror transform. See
[model compatibility facts](docs/model-compatibility-facts.md).

For future Campaign Doctor work, NASolve can also compare a verified Fern
checkpoint candidate directly against another AutoMR run's frozen recipient
intent. This cross-dataset comparison is read-only and descriptive: it reports
source mode/frame context, target-reference context, literal donor-model versus
recipient-target site/identity differences, relative mirror-transform context,
and recipient symmetry/copy-number facts. It does not score, rank, select,
authorize, export, or retry any donor model.

The next planned robustness layer is **Construct Registration**. Its backend
foundation is now implemented and tested, but it is **not yet wired into live
AutoMR/PostMR execution**. The merged core can represent logical construct sites
independently of coordinate chain labels/numbering, freeze Registration Scout
provenance, compare registration across stages, support explicit guided
simple-chain choices, and inventory multiple dataset PDB candidates and run Registration Scout on
them without selecting one.

Scout v1 remains conservative: ordinary identity/renumbering cases can be
described deterministically, while renamed repetitive strands remain ambiguous
rather than being ranked by sequence similarity. The current Oak development
branch adds an **experimental Scout v2 proposal helper** that tests a stricter
design-aware rule: propose a one-to-one chain mapping only when exactly one
complete mapping has zero **unexplained** mismatches after accounting for
explicit target-history and reviewed provider identities. It is proposal-only,
cannot alter coordinates, and is not runtime authority.

Oak's first renamed-real-W v2 shadow run deliberately stayed `AMBIGUOUS`
because the experimental provider evidence omitted A:12=DC and B:4=DG.
After direct verification of the complete four-site identity set in
`MR_frames/5W6W/C_G.pdb` (A:12/A:13=DC; B:3/B:4=DG), the same shadow case
produced exactly one zero-unexplained proposal: A->M, B->N, C->P, D->Q.
That mapping contained 38 exact identities and 4 provider-explained differences;
every alternative retained at least 10 unexplained mismatches. The helper still
reports `runtime_authority = false`. Oak now removes the free-floating
site->code input entirely: provider evidence is derived from the assessed
frame-catalogue model and bound to the existing provider record plus exact model
SHA-256. This provenance-bound implementation remains experimental, but the
focused Construct Registration suite now passes **43 tests locally**, including
explicit rejection of incomplete provider coverage and provider-selector/source
mismatch. The renamed real-W shadow case has also now passed through this
provenance-bound interface: exactly one zero-unexplained A->M/B->N/C->P/D->Q
proposal, with provider evidence derived from the assessed C_G.pdb coordinates,
no caller residue dictionary, and runtime authority still false. Because the
historical run predates structured model_provider provenance, that shadow check
reconstructed only provider facts independently verified from the old run's
model path/source/checksum. A fresh current-schema ED `run_013` preflight was
then created from the same scientific intent and reproduced the identical
unique zero-unexplained mapping using native structured `model_provider`
provenance, eliminating the historical-schema caveat.

The intended live architecture remains: cheap non-mutating Registration Scout
inside AutoMR preflight, ordinary MR first when plausible, authoritative ASU
registration on the actual MR solution before PostMR changes logical sites, and
a separate bounded Registration/Recut Rescue only for reviewed representation
problems. Guided cases use the Registration Net described in
[construct registration](docs/construct-registration.md). A later opt-in Topo Net
extension is being designed specifically for periodic nucleic-acid frameworks:
it separates full input strands, tile hypotheses, the observed periodic crystal
graph and incidental ASU serialization. The design also preserves intended
strand stoichiometry and repeat-bearing/root-strand annotations while allowing
the observed lattice to show partial strand use, reorganized repeat order or
long-period repeat-phase closure rather than forcing the synthesis design onto
the crystal. The minimum real-data validation queue is kept in
[construct-registration-live-checks.md](docs/construct-registration-live-checks.md).

## Preparing an accepted MR solution

After a run reaches `MR_SUCCESS`, prepare it for refinement with:

```bash
./nasolve postmr my_dataset/AutoMR/run_004
```

An AutoMR run has one current PostMR result at a time. To redo PostMR (other
options, another merge), `./nasolve postmr "$RUN" --force-overwrite` first
keeps the current one: `PostMR/` and everything made from it (AutoRefine
rounds and checkpoints, AutoSol, Refine Doctor and their Coot views) are moved,
unchanged, to `PostMRHistory/postmr-NNN/`, with its report records. It then
runs PostMR again, numbered `postmr-NNN+1`, and refinement starts again from
it. Nothing is deleted. The Phaser outputs, metal searches and metal merges
belong to the run and are shared by every result; the Phaser/TFZ gate is
applied again (give `--tfz-override` again if it was needed), and the run
report records each rerun (`postmr_overwrites`).

```bash
./nasolve postmr "$RUN" --history               # list the results, * = current
./nasolve postmr "$RUN" --switch postmr-001     # make a kept result current again
```

`--switch` keeps the current result the same way and moves the chosen one
back, records and all, so AutoRefine, `nasolve show`, AutoSol and Refine
Doctor carry on from it as before (nothing is rerun). A kept result is always
used from the run's own folders: the paths it recorded (including those inside
phenix.refine's `.eff` files) are right again once it is current, so switch to
it rather than opening files in `PostMRHistory/` directly. Close Coot views of
the run before switching.

`MR_REVIEW` runs stop unless the user explicitly supplies
`--allow-mr-review`. Failed MR runs cannot enter PostMR, with one exception:
`--tfz-override` continues from a run whose only problem is a TFZ below 8.0
(`MR_REVIEW`, or `MR_FAILED` below the 7.0 floor). Phaser must have exited
normally, reported a TFZ, written both the model and the map, and used the
reflection data that were requested; any other failure is still refused. The
cut-offs do not change and the run keeps its MR status. The override (TFZ,
original status and message, time) is recorded as `tfz_override` in
`PostMR/report.json` and the run report, written to `postmr.log`, and printed
as a warning. Campaigns do not use it.

For the W/5W6W frame, PostMR uses the fixed standard sites `A:12` and `B:4`.
It applies ordinary DNA/RNA base changes through headless Coot. For a supported
modified nucleotide, Coot first mutates the site to its clean canonical parent
(`DT` for `DE`/`DF`/`5IU`/`DU`, `DA` for `1AP`, `DG` for `S6G`, or `DC` for
`C38`/`DYI`), builds the component from its dictionary, overlaps it, and
replaces the parent. NASolve then restores the
coordinates, occupancies, and B factors of every atom shared with the parent.
This preserves the canonical sugar and phosphate exactly while retaining only
the genuinely modified atoms from the dictionary. Hydrogens are removed.
Unsupported construction stops and asks the user for a model. Full-sequence
mutation uses the same Coot base-mutation path. NASolve restores the original
sugar and phosphate coordinates after every ordinary base change, so a whole
sequence application cannot curl or rotate the inherited backbone.

Modified-residue mutations can also use a local component dictionary without
adding a new curated registry entry. NASolve requires one unambiguous
NARestraints residue record, a supported construction parent derived from its
`Sugar Type` and `Base Analog`, and a matching local `ligands/CODE.cif` under
the NASolve data directory. The included `OHU.cif` enables DNA `D:OHU`
preparation; OHU uses `DT` as its Coot construction parent according to the
NARestraints mapping. Curated overrides remain authoritative, and their
dictionaries are retained even when the residue needs no mutation.

This fallback does not download dictionaries. Generic dictionary validation
checks the component identity; it does not infer arbitrary atom mappings or
establish that every component topology is correct. New chemistry still needs
model inspection, and an absent or ambiguous definition gives a specific
preparation error.

PostMR checks nucleotide phosphates before generating restraints and again
after ReadySet. It removes `OP3` (or legacy `O3P`) only where an incoming
`O3'–P` backbone link confirms an internal phosphate. **OP3/O3P is strictly
user-opt-in, even at a terminus.** An unexpected unlinked OP3 stops preparation
for review rather than being retained automatically or blindly deleted. Numbering gaps and insertion codes do not define
connectivity; chain and `TER` boundaries are respected. Remaining phosphate
atoms, broad bond/angle plausibility, and reference-known backbone links are
checked. Ambiguous alternatives or broken geometry stop preparation with a
specific error. This is a connectivity repair, not a coordinate minimization.

Selecting the standard **W/5W6W recipe** (`-W`, `frame = W`, or
`frame = 5W6W`) explicitly selects its designed **5-prime phosphate at D:1**.
The versioned `5w6w` recipe card contains:

```toml
[chemistry]
terminal_phosphate_sites = ["D:1"]
```

The source and effective sites are printed by AutoMR, `preset check`, and
campaign plan/status. This is recipe-declared chemistry, not an automatic
exception for every terminal residue or permission inferred from coordinates.
Other frames/nonstandard models do not inherit W's sites. A custom campaign
recipe supplies its own explicit chemistry list; omitting the table means no
recipe-authorized phosphates.

An explicit site list may be supplied in `nasolve.txt` with the preferred
`five_prime_phosphate_sites` name; the historical `allow_op3_sites` name remains
readable for old inputs and frozen runs. This is a site-scoped chemistry
declaration, not a boolean. An explicitly supplied list **replaces** the recipe
list; include D:1 when also requesting another site. An explicitly empty list
suppresses recipe phosphate permissions for that variant without editing the raw
coordinates.

At a requested 5-prime terminal site, PostMR preserves a complete valid
P/OP1/OP2/OP3 group, completes a P/OP1/OP2 group that lacks OP3, or constructs a
wholly missing terminal group from the local sugar frame. Ambiguous partial
groups, incoming/internal O3'-P conflicts, cyclic-phosphate-like geometry, and
other contradictory states still fail closed. See the active
[backbone chemistry contract](docs/backbone-chemistry.md). The earlier 1AP
integration diary is retained only as a
[historical record](docs/history/1ap-phosphate-integration.md).

Both checks are recorded under `phosphate_cleanup` in the PostMR report. Raw
Coot and ReadySet outputs remain available; the cleaned ReadySet copy is named
`prepared_model.phosphate_checked.pdb`. Existing runs are unchanged. A model
already refined with an extra OP3 should be rebuilt in a new run and refined
again because removing the atom alone does not reverse earlier distortion.

For reviewed single-atom sulfur substitutions, dictionary overlap does not
determine the final sulfur direction. PostMR projects `S4`, `S1`, or `S6`
along the canonical parent's `C4-O4`, `C2-O2`, or `C6-O6` vector while keeping
the dictionary-derived C-S bond length. The substituted atom inherits the
parent oxygen's occupancy and B factor.

For `DYI`, `N4` is placed along the parent's `C4-N4` line at DYI's C4-N4
length (1.41 A instead of dC's 1.33 A), so the triazole that Coot overlays stays
bonded to it; the other triazole atoms keep the overlay's positions.

For `C38` and `5IU`, PostMR places iodine outward from mapped ring atom `C5`
along the external `C4-C5-C6` bisector, using the reviewed dictionary's C-I
bond length from its ideal-coordinate set. Coot's generated monomer coordinates
are not used for this distance. The iodine inherits the parent `C5` occupancy
and B factor.

The 5W6W restraint stack contains:

- NARestraints output generated from `Std_padd.txt` (`A 11:13` paired with
  `B 5:3`), including its stacking restraints; and
- 17 additional scaffold base-pair definitions from the packaged 5W6W
  secondary-structure template.

The scaffold template contains no stacking pairs and omits the two base pairs
already supplied by `Std_padd.txt`, preventing duplicate restraints.

For a standard or nonstandard run that should restrain only modified chemistry,
use:

```bash
./nasolve postmr RUN --modified-pairs-only
```

PostMR runs the NARestraints guesser after Coot and backbone restoration with
noncanonical-pair guessing enabled. It keeps a guessed pair when either
partner has a noncanonical nucleotide residue code, writes no stacking
restraints, and records all guessed/retained pairs and warnings. A canonical
sequence change alone is not treated as a modification. If no modified pair is
found, the restraint step is a successful no-op and ReadySet still runs.
For a project that also supplies a scaffold EFF, the generated NARestraints
PHIL is authoritative: PostMR removes matching base-pair blocks from the EFF
and retains the non-overlapping project scaffold rather than failing or
double-restraining the pair.

Known problematic Phenix residues use reviewed dictionaries from NASolve's
local ligand library. The `E` token resolves to `DE`; legacy `E` reports frozen
as `8RO` are migrated to `DE` because official CCD `8RO` is a different
compound with an unwanted sulfur-ring topology. `DF` is tied explicitly to
CCD `A1AAZ`. The reviewed dictionaries enforce `DE C4-S4` without `N3-S4`,
`DF C2-S1` without `N3-S1`, and `S6G C6-S6` without `N1-S6`. ReadySet is launched in its own directory with
`hydrogens=False` and its output is rejected if hydrogens appear or atom counts
change unexpectedly.

The curated CIF and the coordinate edit solve different problems. Coot creates
and places the modified residue; the CIF defines its chemical topology and
ideal geometry. Although `phenix.refine` can accept a model plus `1AP.cif`
directly, NASolve still uses ReadySet as the uniform final preparation and
validation gate. ReadySet is not trusted to invent the modification, and it
does not replace the NARestraints inter-residue geometry.

NARestraints v1.1.1 records the `DF` canonical `O2` mapping as the nonexistent
atom `S2`. PostMR corrects this to `S1` only in memory for the current builder
call, records the correction in `report.json`, and never edits the installed
NARestraints workbook.

The `Q` token resolves to official CCD `S6G` and uses `DG` as its canonical
construction parent. NARestraints v1.1.1 also stores its `C5` mapping as `C5 `;
PostMR trims that exact trailing space in the same process-local adapter.

After ReadySet, PostMR also looks for metal ions with NARestraints'
anomalous-scatterer module (HETATM, waters excluded, atomic number 21 or more,
outside nucleotides; Na, Mg, K and Ca are left out). Each one, for example an
Ag merged from the metal search, is recorded under
`report.json["postmr"]["anomalous"]["metal_sites"]` and written to
`PostMR/Restraints/anomalous_scatterers.phil` (f' and f'' start at 0 and are
refined, strategy includes `group_anomalous`) for running `phenix.refine` by
hand. AutoRefine refines the same sites as anomalous scatterers against the
F(+)/F(-) data and writes their groups itself, so that PHIL is not part of the
AutoRefine restraint stack. Metals do not trigger the nucleotide AutoSol
branch. This needs the NARestraints anomalous-scatterers branch; with an older
NARestraints, PostMR stops if the model contains such a metal. For a PostMR run
made before metal detection existed, AutoRefine finds the metals in the PostMR
model itself, so the run does not need to be prepared again.

After ReadySet, PostMR scans nucleotide-like residues for configurable
anomalous elements. The initial trigger set is iodine, bromine, and selenium;
it is element-driven rather than restricted to known residue codes. Element
columns are preferred, with atom-name inference recorded when required. The
candidate sites and whether AutoSol is required are written to `report.json`.

## AutoRefine and checkpoints

`nasolve autorefine RUN` performs one five-macrocycle default refinement. It
uses the current checkpoint model, the original STARANISO observations and
unchanged Free-R flags, the ReadySet-generated ligand dictionary when present,
and the PostMR PHIL/EFF restraint stack, plus any `--restraints` files and
`--coordination` restraints given to this or an earlier round of the branch. A validated AutoSol MTZ contributes
only its Hendrickson-Lattman coefficients; its HA coordinates never replace
known model atoms.

Reflection-array binding is version-gated. Phenix 1.20.x receives explicit
observation, Free-R, and optional experimental-phase file/label command
selectors without the unsupported Data Manager block. Phenix 2.1.x and 2.2.x
receive the same explicit selectors plus file-scoped Data Manager definitions, which
disambiguate MTZ files containing multiple plausible arrays. NASolve records
the discovered version and selected mode in every refinement checkpoint and
report. Unknown, malformed, or unvalidated version families stop before a
refinement directory is allocated rather than guessing a weaker policy.

For ordinary data, AutoRefine selects mean observations. When PostMR records a
heavy atom, it requires `F(+),SIGF(+),F(-),SIGF(-)` and refines `f'` and `f''`
for exact model selections such as `chain B and resid 4 and name I`. The target
is explicitly left `auto`, including when experimental phases are supplied. If
validated AutoSol phases exist but the original data lack a complete anomalous
amplitude quartet, NASolve runs a mean-data, non-anomalous fallback, preserves
its outputs for inspection, and exits with a final error rather than silently
calling the intended anomalous refinement successful.

The default strategy refines reciprocal- and real-space coordinates, group
B-factors, and eligible occupancies; it disables rigid-body, individual-B,
TLS, NCS, reference-model, water-update, hydrogen-addition, and simulated
annealing paths. X-ray/stereochemistry and X-ray/ADP weights are optimized,
the scattering table is `n_gaussian`, and all available processors are used.

Phenix stdout and stderr are written only to the round-local log. The terminal
receives a start line and a compact final card containing initial/final Rwork
and Rfree, their gap, clashscore, bond/angle RMSDs, selected labels, phases,
and anomalous atom selections. Per-cycle R factors are retained in JSON and
`metrics.tsv`.

A result reaches `AUTOREFINE_READY` only when Phenix completed, the modified
residue/heavy-atom inventory survived, `Rwork < Rfree`, and `Rwork < 0.30`.
This is a numerical gate, not final structural approval. Review and failed
attempts remain visible without replacing the current model.

Every round is an immutable checkpoint node with a parent, recipe, input and
output checksums, statistics, compatibility state, and frozen observation,
phase, dictionary, and restraint references. Successful compatible results
become current automatically. `nasolve checkpoints add` can assign a bookmark
to the current node or import a manual Coot model as a review child;
`checkpoints use` selects a reusable branch deliberately. The model advances
between rounds, but map-coefficient/refinement MTZ outputs can never replace
the authoritative STARANISO observations or regenerate the Free-R set.

## Run directories and outputs

Every invocation creates a new numbered directory. Existing runs are never
overwritten:

```text
my_dataset/
├── nasolve.txt
└── AutoMR/
    └── run_001/
        ├── nasolve.input.txt
        ├── automr.log
        ├── report.json
        ├── Model/
        │   ├── source_model.pdb       # present only for --mirror
        │   ├── input_model.pdb
        │   ├── assessment.json
        │   └── seq_base.txt           # optional standard-frame snapshot
        ├── Phaser/
            ├── phaser.eff
            ├── phaser.log
            ├── PHASER.1.pdb
            ├── PHASER.1.mtz
            ├── mr_solution.pdb
            └── mr_solution.mtz
        └── PostMR/
            ├── postmr.log
            ├── report.json
            ├── Model/
            │   ├── mr_solution.pdb
            │   ├── after_coot_raw.pdb
            │   ├── after_coot.pdb
            │   ├── prepared_model.pdb
            │   └── readyset_model.pdb
            ├── Coot/
            │   ├── mutate.py
            │   ├── coot.log
            │   └── parent_A_12_DT.pdb
            ├── Restraints/
            │   ├── Std_padd.txt
            │   ├── narestraints_Std_padd.phil
            │   ├── 5W6W_secondary_structure.eff
            │   ├── DE.cif
            │   ├── DF.cif
            │   └── 1AP.cif
            └── ReadySet/
                ├── ready_set.log
                ├── prepared_model.updated.pdb
                └── prepared_model.ligands.cif
        └── AutoRefine/
            ├── checkpoints.json
            └── round_001/
                ├── autorefine.params
                ├── phenix.refine.log
                ├── metrics.tsv
                ├── report.json
                ├── refined_001.pdb
                ├── refined_001.cif
                └── refined_001_map_coeffs.mtz
```

`Model/input_model.pdb` is the checksum-verified search model actually supplied
to Phaser. Without `--mirror`, heteroatoms and all bytes are preserved from the
selected source. With `--mirror`, the untouched source is retained separately
and the transformed model must preserve its atom, residue, chain, and HETATM
inventory. Phaser is run
with:

- one explicit ensemble named `nasolve_model`;
- `use_hetatm = True`;
- the model checker's polymer-residue count as the NA composition;
- an explicit model RMSD of 1.0 A; and
- one search copy for H3/R3, or three only for the explicit P1 shunt.

The original Phaser outputs are retained. `mr_solution.pdb` and
`mr_solution.mtz` are stable copies selected for the next pipeline layer.

`report.json` is the machine-readable provenance record. It includes the
effective inputs, checksums, residue and heteroatom counts, symmetry evidence,
Phenix version and executable, generated parameters, command, TFZ/LLG, output
paths, and any post-MR mutation plan. `automr.log` is the corresponding concise
human-readable record.

## Result gates

AutoMR classifies the best final-solution TFZ reported by Phaser:

| Result | TFZ | Meaning | Exit code |
| --- | ---: | --- | ---: |
| `MR_SUCCESS` | `>= 8.0` | Accepted MR solution | `0` |
| `MR_REVIEW` | `7.0–7.99` | Red flag; inspect the solution before continuing | `3` |
| `MR_FAILED` | `< 7.0` or missing | Return to the model or inputs | `4` |

A candidate also fails if Phaser exits unsuccessfully or does not produce both
a PDB and MTZ output. Input, discovery, and preflight errors exit with code 2.

`nasolve postmr` and the metal search (`nasolve autosol --metal`) accept
`--tfz-override` to continue from a run that failed or needs review only
because of its TFZ. The thresholds above stay as they are, and each override is
recorded (`tfz_override`) in the report of the step that used it.

## Current scope

AutoMR currently supports PDB search models and Phenix Phaser MR_AUTO. PostMR
implements W/5W6W sites, canonical Coot mutations, curated overrides, supported
local dictionary mutations, complete sequence application, modification-scoped
NARestraints, phosphate connectivity checks, and hydrogen-free ReadySet.
Guarded AutoSol, checkpointed five-cycle Phenix refinement, bounded Refine
Doctor comparisons, and views of the current checkpoint are available. The
[historical DOHU validation record](docs/history/validation-dohu.md)
documents an earlier complete Phenix 2.2.1 execution and user inspection.
Current validation state is summarized in
[`docs/development-handoff.md`](docs/development-handoff.md). NASolve does not yet:

- fetch missing ligand dictionaries or construct arbitrary modified residues
  without a supported mapping and local dictionary;
- perform mirror-side sequence changes through an unmirror/Coot/remirror cycle;
- prepare the 3GBI frame, whose standard-site manifest is not yet defined;
- search unbounded refinement recipes or run several campaign jobs concurrently;
- apply the final H3/R3 notation patch;
- perform construct/ASU registration, guided Registration Net editing, the
  planned modular one-window GUI ([design contract](docs/gui.md)) with
  checkpoint-tree/campaign navigation and CLI-operable actions, topology-informed
  Topo Net framework surgery, or registration-aware recut rescue; or
- search multiple catalogue/dataset models automatically.

These operations are deliberately kept behind later validation gates rather
than being implied by an MR success. Always inspect the molecular-replacement
solution and electron density before treating it as a solved structure.

## Plan and run a dataset campaign

Validate the built-in project preset and freeze the published example inputs
without launching scientific stages:

```bash
./nasolve preset check 5w6w
./nasolve campaign plan examples --dataset DOHU --dataset QiC_120325_0513
./nasolve campaign status examples
```

The planner records valid and blocked datasets independently, input checksums,
resolved configuration, and portable copies of selected models and preset
resources under `NASolveCampaign/`. Status checks detect changed or missing
frozen inputs. Existing dataset files, runs and checkpoint selections are
preserved. A saved plan is immutable; use `status` rather than planning over it.

`DISCOVERED` means input and model selection passed; the scientific preflight
and execution gates still remain. The sequential executor runs those existing
engines and saves progress separately from the immutable plan. For a first
check, run one dataset through PostMR, then continue it:

```bash
./nasolve campaign run examples --dataset DOHU --through postmr
./nasolve campaign status examples
./nasolve campaign run examples --dataset DOHU
```

The second `run` continues the same campaign-owned numbered run after verifying
its completed stages. It does not repeat MR or PostMR. A scientific review or
technical failure stops that dataset while other selected datasets continue.
AutoSol runs only when the prepared model has a supported anomalous candidate;
unaccepted phasing stops for inspection. Numerical refinement success retains
the selected checkpoint and still requires model/map inspection.

Use `campaign pause examples` from another terminal to stop after the active
stage finishes. Keep the execution terminal open; this first executor runs in
the foreground on macOS/Linux. See [campaign execution](docs/campaign-execution.md)
for interruption handling, explicit retries and live-test commands, and
[campaign planning](docs/campaign-planning.md) for preset and input integrity.

## Project presets and model providers

The versioned `5w6w` planning preset describes the current standard workflow.
Future projects can add preset directories rather than new project-name
branches in the workflow code. Later preset schemas can declare an MR catalogue
and fallback, site roles, sequence resources, restraint policy, AutoSol
sequence, metalation recipe, imported provider provenance, registration/cut
recipes and model-search budgets.

NASolve does **not** invoke AlphaFold. A separately developed upstream NAPrep
package may organize designs/data and externally generated model candidates,
but it is optional: carefully prepared folders/manifests remain valid direct
NASolve inputs. Once imported, NASolve owns the crystallographic decision tree,
campaign management, Campaign Doctor, curation/reporting and deposition
provenance.

This keeps project-specific scientific choices in versioned data while the
pipeline retains common validation, provenance, non-overwrite behavior, and
external-tool isolation.

The [development direction](docs/architecture.md#next-development-priorities)
now has the read-only Campaign Doctor provenance prerequisites in place:
checkpoint-candidate description plus donor-checkpoint versus recipient-run
comparison. The next campaign step is a reviewed eligibility policy and bounded
rescue execution; descriptive facts do not themselves select or reuse a model.
Modified-pair restraint geometry remains a separate validation track. Numerical
acceptance and model/map inspection remain separate outcomes; validation scores
retain the scientific context of each project.

## Problems and reproducibility

Start troubleshooting with:

```bash
./nasolve check
```

For an individual run, inspect `automr.log`, `report.json`, and
`Phaser/phaser.log`. When reporting a problem, include the command, NASolve and
Phenix versions, terminal error, and the relevant log excerpt. Please do not
upload unpublished diffraction data or coordinates to a public issue unless
you intend to make them public.

Issues may be reported at
[github.com/vecchioni-lab/NASolve/issues](https://github.com/vecchioni-lab/NASolve/issues).
