"""NASolve command-line interface."""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import math
import os
import shlex
import sys
from pathlib import Path
from typing import Mapping

from .autorefine import AutoRefineError, execute_autorefine
from .autosol import AutoSolPreparationError, execute_autosol
from .autosol_metal import (
    DEFAULT_PARTIAL_MODEL_RMSD,
    FOUND as METAL_FOUND,
    execute_metal_search,
    parse_metals,
)
from .automr import AutoMRInputError, ModelAssessmentError, prepare_automr
from .checkpoints import (
    CheckpointError,
    add_checkpoint,
    list_checkpoints,
    select_checkpoint,
)
from .config import AppConfig, ConfigError, default_config_path, load_config, save_config
from .coot_runtime import (
    CootDiscoveryError,
    discover_coot,
    installation_from_candidate as coot_from_candidate,
    remember_coot,
)
from .coot_view import (
    CootViewError, launch_coot_files, launch_coot_view, resolve_run, resolve_view_profile,
)
from .backbone import BackboneError, requested_backbone_policy, write_backbone_review
from .phenix_runtime import (
    PhenixDiscoveryError,
    discover_phenix,
    installation_from_candidate,
    remember_phenix,
)
from .phaser import PhaserExecutionError, execute_phaser, tfz_override_warning
from .postmr import MERGE_BY_OPTION, PostMRPreparationError, prepare_postmr
from .refine_doctor import RefineDoctorError, execute_refine_doctor


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="nasolve", description="Guarded nucleic-acid structure solution")
    parser.add_argument("--phenix-root", help="one-run Phenix root, phenix_env.sh, or executable override")
    subparsers = parser.add_subparsers(dest="command", required=True)
    configure = subparsers.add_parser("configure", help="save external-tool configuration")
    configure_sub = configure.add_subparsers(dest="configure_target", required=True)
    phenix = configure_sub.add_parser("phenix", help="discover, validate, and remember Phenix")
    phenix.add_argument("path", nargs="?", help="Phenix root, phenix_env.sh, or phenix executable")
    coot = configure_sub.add_parser("coot", help="discover, validate, and remember Coot")
    coot.add_argument("path", nargs="?", help="Coot executable or installation directory")
    workspace = subparsers.add_parser(
        "workspace", help="remember or inspect the active dataset/run on this computer"
    )
    workspace_sub = workspace.add_subparsers(dest="workspace_action", required=True)
    workspace_use = workspace_sub.add_parser(
        "use", help="make a dataset or completed run the active target"
    )
    workspace_use.add_argument("target", type=Path)
    workspace_sub.add_parser("status", help="show the active dataset and run")
    workspace_sub.add_parser("clear", help="forget the active dataset and run")
    preset = subparsers.add_parser("preset", help="validate a versioned project preset")
    preset_sub = preset.add_subparsers(dest="preset_action", required=True)
    preset_check = preset_sub.add_parser("check", help="check a preset and its resource checksums")
    preset_check.add_argument("source", nargs="?", default="5w6w", help="5w6w or a preset TOML file")
    preset_check.add_argument("--json", action="store_true", help="print the structured preset record")
    campaign = subparsers.add_parser("campaign", help="plan, run, and inspect a frozen dataset campaign")
    campaign_sub = campaign.add_subparsers(dest="campaign_action", required=True)
    campaign_plan = campaign_sub.add_parser("plan", help="freeze input and model selection without running stages")
    campaign_plan.add_argument("root", nargs="?", type=Path, default=Path("."), help="parent directory containing datasets")
    campaign_plan.add_argument("--preset", default="5w6w", help="5w6w or a preset TOML file")
    campaign_plan.add_argument("--dataset", action="append", help="exact dataset subdirectory; repeat to select several")
    campaign_plan.add_argument("--frames-dir", type=Path, help="explicit approved MR_frames catalogue root")
    campaign_plan.add_argument("--json", action="store_true", help="print the complete structured plan")
    campaign_status = campaign_sub.add_parser("status", help="verify the existing plan and its frozen inputs")
    campaign_status.add_argument("root", nargs="?", type=Path, default=Path("."), help="campaign parent directory")
    campaign_status.add_argument("--json", action="store_true", help="print structured status and integrity issues")
    campaign_run = campaign_sub.add_parser("run", help="execute or resume selected datasets sequentially")
    campaign_run.add_argument("root", nargs="?", type=Path, default=Path("."), help="campaign parent directory")
    campaign_run.add_argument("--dataset", action="append", help="exact planned dataset name; repeat to select several")
    campaign_run.add_argument(
        "--through", choices=("preflight", "phaser", "postmr", "autosol", "autorefine"),
        default="autorefine", help="stop after this stage (default: autorefine)",
    )
    campaign_run.add_argument("--json", action="store_true", help="print structured final status without progress messages")
    campaign_pause = campaign_sub.add_parser("pause", help="request a pause after the active stage finishes")
    campaign_pause.add_argument("root", nargs="?", type=Path, default=Path("."), help="campaign parent directory")
    campaign_pause.add_argument("--json", action="store_true", help="print structured status")
    campaign_retry = campaign_sub.add_parser("retry", help="schedule a fresh attempt while preserving previous runs")
    campaign_retry.add_argument("root", nargs="?", type=Path, default=Path("."), help="campaign parent directory")
    campaign_retry.add_argument("--dataset", required=True, action="append", help="one exact planned dataset name")
    campaign_retry.add_argument("--json", action="store_true", help="print structured status")
    subparsers.add_parser("check", help="validate NASolve's runtime without solving a structure")
    automr = subparsers.add_parser(
        "automr", help="validate and freeze molecular-replacement inputs"
    )
    automr.add_argument(
        "dataset", nargs="?", type=Path,
        help="dataset directory (default: active workspace, then current directory)",
    )
    frames = automr.add_mutually_exclusive_group()
    frames.add_argument(
        "-W", "--w-frame", dest="frame", action="store_const", const="W",
        help="use the standard 5W6W/W frame",
    )
    frames.add_argument(
        "-3GBI", dest="frame", action="store_const", const="3GBI",
        help="use the standard 3GBI frame",
    )
    frames.add_argument("--frame", help="standard frame name (W, 5W6W, or 3GBI)")
    automr.add_argument("--pair", help="ordered standard-site pair, for example D:T")
    automr.add_argument(
        "--model",
        help=(
            "explicit MR model selector; in standard mode search the dataset and "
            "selected frame catalogue, otherwise use a dataset-relative model"
        ),
    )
    automr.add_argument(
        "--show", action="store_true",
        help="with --execute: open the Phaser model and map in Coot afterwards",
    )
    automr.add_argument(
        "--coot", help="with --show: one-run Coot executable override"
    )
    phaser_data = automr.add_mutually_exclusive_group()
    phaser_data.add_argument(
        "-I", dest="phaser_data", action="store_const", const="I",
        help="Phaser uses the MTZ's merged intensities (I/SIGI)",
    )
    phaser_data.add_argument(
        "-F", dest="phaser_data", action="store_const", const="F",
        help=(
            "Phaser uses the MTZ's merged amplitudes (F/SIGF); the default "
            "unless nasolve.txt sets phaser_data"
        ),
    )
    phaser_data.add_argument(
        "--phaser-data", dest="phaser_data", metavar="{F,I}",
        help="long form of -F/-I",
    )
    automr.add_argument(
        "--allow-p1-standard", action="store_true",
        help="strongly discouraged: allow a standard frame in P1 using three MR copies",
    )
    automr.add_argument(
        "--config", type=Path,
        help="input file (default: DATASET/nasolve.txt; generated there when absent)",
    )
    automr.add_argument(
        "--frames-dir", type=Path,
        help="approved MR frame directory (normally discovered from the repository/package)",
    )
    automr.add_argument(
        "--execute", action="store_true",
        help="run Phenix Phaser after the guarded preflight",
    )
    automr.add_argument(
        "--mirror", action="store_true",
        help="mirror the selected D/L nucleic-acid model with NARestraints before MR",
    )
    postmr = subparsers.add_parser(
        "postmr", help="prepare an accepted Phaser solution for refinement"
    )
    postmr.add_argument(
        "run", nargs="?", type=Path,
        help="completed AutoMR run directory (default: active workspace run)",
    )
    postmr.add_argument("--coot", help="one-run Coot executable override")
    starting_model = postmr.add_mutually_exclusive_group()
    starting_model.add_argument(
        "--original-model", action="store_true",
        help=(
            "start from the original Phaser model even if metal sites were merged "
            "into it in Coot (Phaser/*-merged.pdb)"
        ),
    )
    starting_model.add_argument(
        "--model", metavar="FILE",
        help=(
            "start from this model, e.g. one with merged metal sites: a file name in the "
            "run's Phaser/ folder (e.g. mr_solution-merged-2.pdb) or a path. A model saved "
            "by hand is accepted with a warning and compared with the Phaser model. "
            "Default: the newest merge saved with the NASolve merge command, else the "
            "Phaser model"
        ),
    )
    postmr.add_argument(
        "--allow-mr-review", action="store_true",
        help="explicitly continue from a TFZ 7.0-7.99 MR_REVIEW result",
    )
    postmr.add_argument(
        "--tfz-override", action="store_true",
        help=(
            "continue from a Phaser result whose only problem is a TFZ below 8.0 "
            "(MR_REVIEW, or MR_FAILED below the 7.0 floor); the cut-offs are not "
            "changed and the override is recorded in the report"
        ),
    )
    postmr.add_argument(
        "--modified-pairs-only",
        action="store_true",
        help="guess base pairs and restrain only pairs containing a modified nucleotide",
    )
    results = postmr.add_mutually_exclusive_group()
    results.add_argument(
        "--force-overwrite", action="store_true",
        help=("rerun PostMR on a run that already has one. The current PostMR and everything "
              "made from it (AutoRefine rounds and checkpoints, AutoSol, Refine Doctor, their "
              "Coot views) are kept, unchanged, as a numbered result in "
              "PostMRHistory/postmr-NNN/; go back with --switch. Phaser outputs, metal "
              "searches and metal merges are shared by all results"),
    )
    results.add_argument(
        "--history", action="store_true",
        help="list this run's PostMR results (current and kept) and exit",
    )
    results.add_argument(
        "--switch", metavar="ID",
        help=("make a kept PostMR result current again, e.g. postmr-001 (see --history); "
              "the current one is kept first. Nothing is rerun"),
    )
    postmr.add_argument(
        "--no-narestraints", action="store_true",
        help=("runs without a frame: skip NARestraints (by default it guesses every "
              "base pair and restrains them and stacking)"),
    )
    postmr.add_argument(
        "--allow-unreviewed-backbone", action="store_true",
        help=("experimental: continue at explicitly marked non-standard backbone "
              "sites without validating their linkage chemistry"),
    )
    backbone_review = subparsers.add_parser(
        "backbone-review",
        help="inspect experimental backbone sites in Coot and record human review",
    )
    backbone_review.add_argument(
        "run", nargs="?", type=Path,
        help="NASolve run (default: active workspace run)",
    )
    backbone_review.add_argument("--coot", help="one-run Coot executable override")
    autosol = subparsers.add_parser(
        "autosol",
        help="MR-SAD AutoSol: search for named metal ions after Phaser (--metal), "
             "or phase from a nucleotide heavy atom after PostMR",
    )
    autosol.add_argument(
        "run", nargs="?", type=Path,
        help="AutoMR run directory (default: active workspace run); without --metal it "
             "must be POSTMR_READY",
    )
    autosol.add_argument(
        "--metal", action="append", metavar="ELEMENT",
        help="search for this metal right after Phaser, e.g. --metal AG; repeat or use "
             "AG,HG for several (the first is AutoSol's atom_type)",
    )
    autosol.add_argument(
        "--rmsd", type=float, default=None, metavar="A",
        help="estimated RMSD of the Phaser model for the metal search "
             "(autosol.phasing.partpdb_rms; default 1.0)",
    )
    autosol.add_argument(
        "--sequence", type=Path, metavar="FILE",
        help="sequence file for the metal search (default: the frame's seq_base.txt "
             "frozen by AutoMR, else the chains of the Phaser model)",
    )
    autosol.add_argument(
        "--allow-mr-review", action="store_true",
        help="allow the metal search on a Phaser result that needs review (TFZ 7-8)",
    )
    autosol.add_argument(
        "--tfz-override", action="store_true",
        help=(
            "metal search: continue from a Phaser result whose only problem is a TFZ "
            "below 8.0 (MR_REVIEW, or MR_FAILED below the 7.0 floor); the cut-offs are "
            "not changed and the override is recorded in the report"
        ),
    )
    autosol.add_argument(
        "--original-model", action="store_true",
        help="metal search: use the Phaser model as it is, without first building the "
             "residues the AutoMR run asks for (default: build them with Coot, as PostMR does)",
    )
    autosol.add_argument(
        "--no-coot", action="store_true",
        help="do not open Coot when the metal search finds sites",
    )
    autosol.add_argument(
        "--coot", help="one-run Coot executable override (also used to build the "
                       "AutoMR residues before the metal search)",
    )
    autorefine = subparsers.add_parser(
        "autorefine", help="run one quiet, checkpointed Phenix refinement round"
    )
    autorefine.add_argument(
        "run", nargs="?", type=Path,
        help="completed PostMR/AutoSol run directory (default: active workspace run)",
    )
    autorefine.add_argument(
        "--from", dest="from_checkpoint",
        help="checkpoint ID or bookmark to branch from (default: current)",
    )
    autorefine.add_argument(
        "--recipe", default="AutoRefine/default",
        help="refinement recipe label recorded in provenance",
    )
    autorefine.add_argument(
        "--cycles", type=int, default=5,
        help="number of refinement macrocycles (default: 5)",
    )
    autorefine.add_argument(
        "--restraints", action="append", default=[], type=Path, metavar="FILE",
        help=(
            "extra restraint file for this round: PHIL (.eff, .phil, .params), e.g. a "
            "secondary-structure .eff, or a CIF dictionary (.cif); repeatable. It is "
            "copied into the round, recorded with its checksum, and kept by later "
            "rounds from this round's checkpoint"
        ),
    )
    autorefine.add_argument(
        "--name", metavar="NAME",
        help=(
            "name this round's checkpoint, e.g. \"Ag sqp\" (letters, numbers, spaces, '.', "
            "'_' and '-'; not used before, and not like an ID such as refine-006). The "
            "folder stays round_NNN; use the name with --from NAME, nasolve show RUN "
            "--checkpoint NAME and nasolve checkpoints use; checkpoints list shows it"
        ),
    )
    autorefine.add_argument(
        "--coordination", action="append", default=[], metavar="METAL=DONOR,DONOR",
        help=(
            "restrain a metal site to its binding partners, e.g. B:101=B:4/N2T,A:12/O4 "
            "(metal CHAIN:RESID[/ATOM], donors CHAIN:RESID/ATOM); repeatable, one per "
            "metal. Bond lengths from the lab table (Ag-O 2.5, Ag-N 2.3, Hg-O 2.1, "
            "Hg-N 2.1 A), sigma 0.2 A; with two donors also the angle donor-donor-metal "
            "0 deg, sigma 3 (keeps it linear); no angle for more donors unless --geometry. "
            "Kept by later rounds from this round's checkpoint. METAL=drop (e.g. "
            "B:101=drop) removes a metal's inherited coordination, its geometry included, "
            "from this round on; with a new METAL=DONOR,... in the same command it "
            "replaces it"
        ),
    )
    autorefine.add_argument(
        "--model", type=Path, metavar="FILE",
        help=(
            "start this round from FILE (a PDB, e.g. a model edited in Coot) instead of "
            "the model of the checkpoint it continues (--from, or the current one); data, "
            "phases and restraints still come from that checkpoint. FILE is copied into "
            "the round and left unchanged"
        ),
    )
    autorefine.add_argument(
        "--fix-xyz", action="append", default=[], metavar="CHAIN:RESID[/ATOM]",
        help=(
            "keep this atom (e.g. a heavy atom) in place for this round: it is left out of "
            "coordinate refinement; its occupancy, B and anomalous terms are still refined. "
            "Repeat for more atoms. Without an atom name: the residue's only atom (e.g. "
            "B:101), or every atom of a residue with several (e.g. A:12, the whole "
            "nucleotide). Not kept by later rounds"
        ),
    )
    autorefine.add_argument(
        "--geometry", action="append", default=[], metavar="[METAL=]PRESET",
        help=(
            "preset coordination geometry for a --coordination site: sqp = square planar "
            "(4 donors, listed in order around the square; each donor-metal-donor angle "
            "between neighbours, the last with the first, 90 deg, sigma 6; the metal and "
            "its donors in one plane, sigma 0.2 A). A bare PRESET "
            "applies to the only --coordination; with several, name the metal, e.g. "
            "B:101=sqp"
        ),
    )
    autofdp = subparsers.add_parser(
        "autofdp",
        help="measure metal occupancy by f'' refinement from an AutoRefine round, or "
             "from a model and an MTZ, optionally ending with a final round from a .eff",
        description=(
            "Hold coordinates, B and occupancy, fix f' at theory for the collection "
            "wavelength, refine f'' alone, and adjust occupancy until refined f'' is "
            "within 10% of theory (--acceptance_absolute: within a fixed number of "
            "electrons). Give an AutoRefine round folder "
            "(RUN/AutoRefine/round_NNN): its refined_NNN.pdb is the starting model, "
            "the reflection file its refined_NNN.eff refined against is the MTZ, and "
            "that .eff is the final round's (as --final-eff). Or give a starting "
            "model (PDB) and an MTZ with anomalous data and Free-R flags. Labels, "
            "flags and wavelength are read from the MTZ, the metal sites from the "
            "model. Steps "
            "1 to 3 are implemented: copy the model and set each metal's B to the "
            "mean B of its neighbouring nucleotides (step 1); run ReadySet (no "
            "hydrogens) for the restraint dictionaries and one phenix.refine round "
            "with every strategy off except the anomalous scatterers (f' fixed at "
            "theory, f'' refined from 0) (step 2); then, one site at a time and the "
            "one furthest from theory first, lower the occupancy if f'' is below "
            "theory or raise it if above, and run the same round again, until f'' is "
            "accepted or the site has had --max-iterations adjustments "
            "(step 3). Coot is not opened for these rounds: the maps of an "
            "f''-only round are not diagnostic. With --final-eff, the run ends "
            "(converged or not) with a final round that uses every setting of that "
            "manual .eff, "
            "with AutoFDP's model, the metal occupancies held and f'/f'' fixed at "
            "the calibrated values; its result opens in Coot. The final round is "
            "PARTIALLY IMPLEMENTED: it also serves as the B confirmation, and how "
            "its starting parameters are given may change. The identity check is "
            "NOT IMPLEMENTED YET. See docs/autofdp.md."
        ),
    )
    autofdp.add_argument(
        "inputs", type=Path, nargs="+", metavar="ROUND | MODEL.pdb DATA.mtz",
        help="an AutoRefine round folder (RUN/AutoRefine/round_NNN; its "
             "refined_NNN.pdb, the MTZ its refined_NNN.eff names, and that .eff as "
             "the final round's), or the starting model (PDB format) and the "
             "reflection file with anomalous data and Free-R flags, in either order",
    )
    autofdp.add_argument(
        "--output", type=Path, metavar="DIR",
        help=("folder in which a new run_NNN is made (default: AutoFDP inside the AutoRefine "
              "round when one is given, else AutoFDP beside the MTZ)"),
    )
    autofdp.add_argument(
        "--site", action="append", default=[], metavar="SITE",
        help="metal site whose B step 1 sets, e.g. B:101; repeatable (default: every "
             "metal site). Every metal site is still refined in the f'' round",
    )
    autofdp.add_argument(
        "--wavelength", type=float, metavar="A",
        help="X-ray wavelength in A, when the MTZ header has none (default: MTZ header)",
    )
    autofdp.add_argument(
        "--cif", action="append", default=[], type=Path, metavar="FILE",
        help="restraint dictionary to give ReadySet and phenix.refine for a residue; "
             "repeatable (ReadySet makes the others; curated NASolve residues are automatic)",
    )
    autofdp.add_argument(
        "--element", action="append", default=[], metavar="SITE=ELEMENT",
        help="(later step, not used yet) treat a site as another element, e.g. B:101=HG (renamed in a new checkpoint)",
    )
    autofdp.add_argument(
        "--candidates", metavar="ELEMENT[,ELEMENT...]",
        help="(later step, not used yet) elements compared in the identity check (default: AG,HG plus the model's)",
    )
    autofdp.add_argument(
        "--theory", action="append", default=[], metavar="ELEMENT=FDP",
        help="theoretical f'' to compare with, e.g. HG=10.17; repeatable "
             "(default: cctbx Henke at the MTZ wavelength)",
    )
    autofdp.add_argument(
        "--acceptance_absolute", "--acceptance-absolute", dest="acceptance_absolute",
        type=float, metavar="E",
        help="refined f'' within E electrons of theory counts as matching "
             "(default: within 10%% of the theoretical f'' of each site's element)",
    )
    autofdp.add_argument(
        "--max-iterations", type=int, default=5, metavar="N",
        help="occupancy adjustments (one f'' round each) per metal site before the "
             "site goes to review (default: 5; 0 runs the first round only)",
    )
    autofdp.add_argument(
        "--cycles", type=int, default=3, metavar="N",
        help="phenix.refine macrocycles in each f'' round (default: 3)",
    )
    autofdp.add_argument(
        "--b-start", default="surrounding", metavar="surrounding|model|VALUE",
        help="site B at the start: mean of coordinating nucleotides (default), the model's, or a number",
    )
    autofdp.add_argument(
        "--b-step", type=float, default=20.0, metavar="A2",
        help="(later step, not used yet) B change when the difference map calls for B instead of occupancy (default: 20)",
    )
    autofdp.add_argument(
        "--nudge", type=float, metavar="Q",
        help="start the metal site at its occupancy in the model (AutoRefine's) plus Q, "
             "e.g. 0.05 (negative lowers it; two decimals, within --occupancy-floor and 1). "
             "One site for now: the model's only metal site, or the one --site names",
    )
    autofdp.add_argument(
        "--occupancy-floor", type=float, default=0.05, metavar="Q",
        help="lowest occupancy AutoFDP sets; a site whose f'' is still below theory "
             "there goes to review (default: 0.05)",
    )
    autofdp.add_argument(
        "--map-sigma", type=float, default=3.0, metavar="S",
        help="(later step, not used yet) mFo-DFc peak or hole at the site that counts as significant (default: 3.0)",
    )
    autofdp.add_argument(
        "--no-confirm-b", action="store_true",
        help="(not used: the final round, --final-eff, serves as the B confirmation "
             "for now) skip the round that refines only the sites' B at fixed "
             "occupancy and f''",
    )
    autofdp.add_argument(
        "--final-eff", type=Path, metavar="MANUAL.eff",
        help="parameters of a manual phenix.refine run (e.g. the GUI's "
             ".phenix/project_data/refine_NN.eff). After the f'' rounds, whether or "
             "not every site converged, a final round uses all of its settings with "
             "AutoFDP's model, the metal sites' occupancy held and f'/f'' fixed at the "
             "last values, and opens the result in Coot. Not with an AutoRefine round, "
             "whose refined_NNN.eff is used",
    )
    autofdp.add_argument(
        "--plan", action="store_true",
        help="check the inputs and show what was read (labels, Free-R flags, "
             "wavelength, theory, B changes) without refining or writing anything",
    )
    autofdp.add_argument(
        "--no-coot", action="store_true",
        help="do not open the final round in Coot (only a final round opens Coot)",
    )
    autofdp.add_argument(
        "--coot", type=Path, metavar="PATH",
        help="Coot executable for the final round's view (default: the configured Coot)",
    )
    autofdp.add_argument(
        "--phenix-root", type=Path, metavar="PATH",
        help="Phenix installation (default: the configured Phenix)",
    )
    doctor = subparsers.add_parser(
        "refine-doctor",
        aliases=["refine_doctor"],
        help="audit and triage a refinement with bounded checkpoint branches",
    )
    doctor.add_argument(
        "run", nargs="?", type=Path,
        help="completed PostMR/AutoRefine run directory (default: active workspace run)",
    )
    doctor.add_argument(
        "--from", dest="from_checkpoint",
        help="checkpoint ID or bookmark to diagnose (default: current)",
    )
    doctor.add_argument(
        "--cycles", type=int, default=3,
        help="macrocycles per bounded diagnostic branch (default: 3)",
    )
    doctor.add_argument(
        "--max-trials", type=int, default=5,
        help="maximum eligible Doctor trials, 1-10 (default: 5)",
    )
    checkpoints = subparsers.add_parser(
        "checkpoints", help="list, bookmark, import, or select refinement checkpoints"
    )
    checkpoint_sub = checkpoints.add_subparsers(dest="checkpoint_action", required=True)
    checkpoint_list = checkpoint_sub.add_parser("list", help="list the checkpoint tree")
    checkpoint_list.add_argument("run", nargs="?", type=Path)
    checkpoint_add = checkpoint_sub.add_parser(
        "add", help="bookmark the current checkpoint or import a manual model"
    )
    checkpoint_add.add_argument("run", nargs="?", type=Path)
    checkpoint_add.add_argument("--name", required=True, help="user-visible checkpoint name")
    checkpoint_add.add_argument("--model", type=Path, help="manual PDB model to import")
    checkpoint_add.add_argument(
        "--mtz", type=Path,
        help="deliberate replacement observation MTZ for an imported model",
    )
    checkpoint_add.add_argument(
        "--from", dest="from_checkpoint",
        help="parent checkpoint ID or bookmark (default: current)",
    )
    checkpoint_use = checkpoint_sub.add_parser("use", help="select a reusable checkpoint")
    checkpoint_use.add_argument(
        "run_or_checkpoint",
        help="run path, or checkpoint ID/bookmark when an active run is selected",
    )
    checkpoint_use.add_argument(
        "checkpoint", nargs="?",
        help="checkpoint ID/bookmark when an explicit run path is supplied",
    )
    show = subparsers.add_parser(
        "show", help=(
            "open a completed run stage (or, with --live, a running refinement) in an "
            "isolated graphical Coot session"
        )
    )
    show.add_argument(
        "target", nargs="?",
        help=(
            "AutoMR/run_NNN or AutoMR/run_NNN/AutoSolMetal/run_NNN folder (older "
            "searches: AutoSolMetal/run_NNN; relative paths are tried from here, "
            "then from the active dataset), 'last', or omit to use the active "
            "workspace run"
        ),
    )
    show.add_argument(
        "dataset", nargs="?", type=Path,
        help="dataset directory required by 'show last'",
    )
    show.add_argument(
        "--stage", choices=("automr", "metal", "postmr", "autosol", "autorefine"),
        help="view a specific stage instead of the selected current checkpoint",
    )
    show.add_argument(
        "--checkpoint",
        help=("open a specific checkpoint (ID such as refine-006, or its name) without "
              "changing the current selection"),
    )
    show.add_argument(
        "--live", action="store_true",
        help=(
            "the AutoRefine round that is running: its newest snapshot (saved after every "
            "macro-cycle) with the round's start model; a 'NASolve live' toolbar button loads "
            "the next one. Without a running round, the last round that saved snapshots"
        ),
    )
    show.add_argument("--coot", help="one-run Coot executable override")
    return parser


def _narestraints_version() -> str:
    try:
        return importlib.metadata.version("NARestraints")
    except importlib.metadata.PackageNotFoundError:
        return "not installed"


def _run_report_path(path: Path) -> Path:
    selected = path.expanduser().resolve()
    return selected if selected.name == "report.json" else selected / "report.json"


def _workspace_dataset(
    explicit: Path | None,
    config: AppConfig,
    *,
    current_directory_fallback: bool = True,
) -> Path:
    value: Path | None = explicit
    if value is None and config.workspace.dataset:
        value = Path(config.workspace.dataset)
    if value is None and current_directory_fallback:
        value = Path(".")
    if value is None:
        raise ConfigError(
            "No active dataset. Run 'nasolve workspace use DATASET' or pass a path."
        )
    dataset = value.expanduser().resolve()
    if not dataset.is_dir():
        raise ConfigError(f"Workspace dataset does not exist: {dataset}")
    return dataset


def _workspace_run(explicit: Path | None, config: AppConfig) -> Path:
    value = explicit or (Path(config.workspace.run) if config.workspace.run else None)
    if value is None:
        raise ConfigError(
            "No active run. Run 'nasolve workspace use RUN' or pass a run path."
        )
    report_path = _run_report_path(value)
    try:
        report = json.loads(report_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ConfigError(f"Active run has no readable report: {report_path}") from exc
    if not isinstance(report, Mapping):
        raise ConfigError(f"Active run report is not a JSON object: {report_path}")
    if report.get("workflow") != "automr":
        raise ConfigError(f"Active run is not a NASolve AutoMR run: {report_path.parent}")
    return report_path.parent


def _remember_workspace(config: AppConfig, run: Path) -> None:
    resolved = run.expanduser().resolve()
    config.workspace.run = str(resolved)
    config.workspace.dataset = str(
        resolved.parent.parent if resolved.parent.name == "AutoMR" else resolved.parent
    )


def _workspace(args: argparse.Namespace) -> int:
    try:
        config = load_config()
        if args.workspace_action == "clear":
            config.workspace.dataset = None
            config.workspace.run = None
            saved_at = save_config(config)
            print("Active NASolve workspace cleared.")
            print(f"Saved: {saved_at}")
            return 0
        if args.workspace_action == "use":
            target = args.target.expanduser().resolve()
            report_path = _run_report_path(target)
            if report_path.is_file():
                run = _workspace_run(target, config)
                _remember_workspace(config, run)
            else:
                if not target.is_dir():
                    raise ConfigError(f"Workspace target does not exist: {target}")
                config.workspace.dataset = str(target)
                config.workspace.run = None
            saved_at = save_config(config)
            print(f"Active dataset: {config.workspace.dataset}")
            print(f"Active run: {config.workspace.run or 'none'}")
            print(f"Saved: {saved_at}")
            return 0
        print(f"Active dataset: {config.workspace.dataset or 'none'}")
        print(f"Active run: {config.workspace.run or 'none'}")
        print(f"Configuration: {default_config_path()}")
        return 0
    except ConfigError as exc:
        print(f"Workspace error: {exc}", file=sys.stderr)
        return 2


def _preset(args: argparse.Namespace) -> int:
    from .presets import PresetError, load_preset

    try:
        preset = load_preset(args.source)
    except PresetError as exc:
        print(f"Preset error: {exc}", file=sys.stderr)
        return 2
    if args.json:
        print(json.dumps(preset.to_dict(), indent=2, sort_keys=True))
    else:
        print(f"Preset: {preset.id} {preset.version}")
        print(f"Source: {preset.source}")
        print(f"Configuration SHA-256: {preset.config_sha256}")
        print(f"Validated resources: {len(preset.resources)}")
        print("Recipe 5'-phosphate/OP3 sites: " + (", ".join(preset.terminal_phosphate_sites) or "none"))
    return 0


def _campaign(args: argparse.Namespace) -> int:
    from .campaigns import CampaignError, plan_campaign

    try:
        if args.campaign_action == "plan":
            result = plan_campaign(
                args.root,
                preset=args.preset,
                datasets=tuple(args.dataset) if args.dataset is not None else None,
                frames_directory=args.frames_dir,
            )
        else:
            from .campaign_execution import (
                execute_campaign, execution_status, request_pause, retry_dataset,
            )

            if args.campaign_action == "run":
                result = execute_campaign(
                    args.root,
                    datasets=tuple(args.dataset) if args.dataset is not None else None,
                    through=args.through,
                    phenix_root=args.phenix_root,
                    progress=None if args.json else lambda message: print(message, flush=True),
                )
            elif args.campaign_action == "pause":
                result = request_pause(args.root)
            elif args.campaign_action == "retry":
                if len(args.dataset) != 1:
                    raise CampaignError("campaign retry requires exactly one --dataset")
                result = retry_dataset(args.root, args.dataset[0])
            else:
                result = execution_status(args.root)
    except CampaignError as exc:
        print(f"Campaign error: {exc}", file=sys.stderr)
        return 2
    counts = result["counts"]
    execution = result.get("execution")
    if args.json:
        print(json.dumps(result, indent=2, sort_keys=True))
    else:
        print(f"Campaign: {args.root.expanduser().resolve()}")
        print(f"Plan: {result['plan_path']}")
        print(f"Preset: {result['preset']['id']} {result['preset']['version']}")
        if execution is None:
            print("Input and model selection only; scientific preflight and stage execution are pending.")
            print(
                f"Datasets: {counts['total']} total, {counts['discovered']} discovered, "
                f"{counts['blocked']} blocked"
            )
        else:
            print(f"Execution: {execution['state']}")
            print(f"Datasets: {counts['total']} planned")
            if execution.get("pause_requested"):
                print("Pause requested; the active stage will finish before execution stops.")
        if "integrity" in result:
            print(f"Frozen input integrity: {result['integrity']}")
        progress_by_id = {
            item["id"]: item for item in execution["datasets"]
        } if execution is not None else {}
        for planned in result["datasets"]:
            item = {**planned, **progress_by_id.get(planned["id"], {})}
            integrity = f"; integrity {item['integrity']}" if "integrity" in item else ""
            print(f"  {item['id']}: {item['status']}{integrity}")
            effective = planned.get("effective_config")
            if effective is not None:
                from .phosphate import phosphate_intent_summary
                print("    " + phosphate_intent_summary(
                    effective.get("allow_op3_sites", []), effective.get("phosphate_intent")))
                if effective.get("sequence_reference"):
                    print(f"    Sequence reference: {effective['sequence_reference']}")
                if effective.get("sequence_thread"):
                    print(f"    Sequence thread: {effective['sequence_thread']['id']}")
                if effective.get("model_selector"):
                    provider = effective.get("model_provider") or {}
                    location = provider.get("location", "explicit")
                    print(
                        f"    Model override: {effective['model_selector']} "
                        f"({location})"
                    )
            if item.get("diagnostic"):
                print(f"    {item['diagnostic']}")
            if item.get("run"):
                print(f"    Run: {args.root.expanduser().resolve() / item['run']}")
            if item.get("next_stage"):
                print(f"    Next stage: {item['next_stage']}")
            if item.get("checkpoint"):
                print(f"    Checkpoint: {item['checkpoint']}")
                if item.get("run"):
                    command = [
                        "./nasolve", "show", str(args.root.expanduser().resolve() / item["run"]),
                        "--checkpoint", item["checkpoint"],
                    ]
                    print(f"    Inspect: {shlex.join(command)}")
            if item.get("numerical_success"):
                print("    Numerical refinement criteria passed; inspect the model and maps.")
            if item.get("duplicate_of"):
                print(f"    Same observation bytes as {item['duplicate_of']}")
            for issue in item.get("integrity_issues", []):
                print(f"    {issue}")
        for issue in result.get("integrity_issues", []):
            print(f"  {issue}")
    flagged = counts["blocked"] or result.get("integrity") == "DRIFT"
    if execution is not None:
        flagged = flagged or any(
            item["status"] in {"BLOCKED", "NO_SOLUTION", "AWAITING_INSPECTION", "DRIFT"}
            for item in execution["datasets"]
        )
    return 3 if flagged else 0


def _configure_phenix(path: str | None) -> int:
    candidate = path
    if not candidate:
        if not sys.stdin.isatty():
            print("Phenix path is required in non-interactive mode.", file=sys.stderr)
            return 2
        candidate = input("Phenix installation folder or phenix_env.sh: ").strip()
    try:
        installation = installation_from_candidate(candidate)
        config = load_config()
        remember_phenix(config, installation)
        saved_at = save_config(config)
    except (ConfigError, PhenixDiscoveryError) as exc:
        print(f"Phenix configuration failed: {exc}", file=sys.stderr)
        return 1
    print(f"Phenix {installation.version}: OK")
    print(f"Source: {installation.source}")
    print(f"Root: {installation.root}")
    print(f"Saved: {saved_at}")
    return 0


def _configure_coot(path: str | None) -> int:
    candidate = path
    if not candidate:
        if not sys.stdin.isatty():
            print("Coot path is required in non-interactive mode.", file=sys.stderr)
            return 2
        candidate = input("Coot executable or installation folder: ").strip()
    try:
        installation = coot_from_candidate(candidate)
        config = load_config()
        remember_coot(config, installation)
        saved_at = save_config(config)
    except (ConfigError, CootDiscoveryError) as exc:
        print(f"Coot configuration failed: {exc}", file=sys.stderr)
        return 1
    print(f"Coot {installation.version}: OK")
    print(f"Executable: {installation.executable}")
    print(f"Saved: {saved_at}")
    return 0


def _check(explicit: str | None) -> int:
    print(f"Python {sys.version.split()[0]}: OK")
    na_version = _narestraints_version()
    print(f"NARestraints {na_version}: " + ("OK" if na_version != "not installed" else "MISSING"))
    try:
        config = load_config()
        installation = discover_phenix(config, explicit=explicit)
        saved_at = None
        if explicit is None:
            remember_phenix(config, installation)
            saved_at = save_config(config)
    except (ConfigError, PhenixDiscoveryError) as exc:
        print(f"Phenix: NOT CONFIGURED\n{exc}")
        print(f"Configuration file: {default_config_path()}")
        return 1
    print(f"Phenix {installation.version}: OK")
    print(f"Source: {installation.source}")
    for name, executable in installation.executables.items():
        print(f"  {name}: {executable}")
    if saved_at:
        print(f"Remembered: {saved_at}")
    try:
        coot = discover_coot(config)
        remember_coot(config, coot)
        save_config(config)
    except CootDiscoveryError as exc:
        print("Coot: NOT CONFIGURED (needed only when PostMR must mutate supported bases)")
        print(str(exc))
    else:
        print(f"Coot {coot.version}: OK")
        print(f"  coot: {coot.executable}")
    return 0 if na_version != "not installed" else 1


def _print_metal_merge_hint(merge) -> None:
    if merge is None:
        return
    print(
        "To keep the sites: in Coot click the NASolve toolbar button -> "
        "'Merge metal sites and save' (or run nasolve_merge_metal_sites() in "
        "Calculate > Scripting > Python)."
    )
    print(f"Merged model will be saved as: {merge.output_directory / (merge.merged_stem + '.pdb')}")
    print(f"'nasolve postmr {merge.run_directory}' then starts from the newest merged model "
          "(--model NAME picks another).")
    for warning in merge.warnings:
        print(f"Warning: {warning}")


def _open_phaser_view(args: argparse.Namespace, phaser) -> None:
    """Open Phaser's model and map in Coot; a Coot problem never fails the run."""
    later = f"Open in Coot with: nasolve show {phaser.run_directory} --stage automr"
    if phaser.solution_pdb is None or phaser.solution_mtz is None:
        return
    if not args.show:
        print(later)
        return
    try:
        config = load_config()
        coot = discover_coot(config, explicit=args.coot)
        remember_coot(config, coot)
        save_config(config)
        view = launch_coot_view(phaser.run_directory, coot.executable, stage="automr")
    except (ConfigError, CootDiscoveryError, CootViewError) as exc:
        print(f"Coot view error: {exc}", file=sys.stderr)
        print(later)
        return
    print(f"Opened Coot (PID {view.pid}) with the Phaser model and map")
    print(f"Coot log: {view.log_path}")


def _automr(args: argparse.Namespace) -> int:
    if args.show and not args.execute:
        print("AutoMR input error: --show applies only with --execute", file=sys.stderr)
        return 2
    if args.coot and not args.show:
        print("AutoMR input error: --coot applies only with --show", file=sys.stderr)
        return 2
    try:
        config = load_config()
        dataset = _workspace_dataset(args.dataset, config)
        installation = discover_phenix(config, explicit=args.phenix_root)
        if args.phenix_root is None:
            remember_phenix(config, installation)
            save_config(config)
        result = prepare_automr(
            dataset,
            config_path=args.config,
            frame_override=args.frame,
            pair_override=args.pair,
            model_override=args.model,
            frames_dir=args.frames_dir,
            allow_p1_standard=args.allow_p1_standard,
            mirror=args.mirror,
            mtz_dump_executable=installation.executables.get("phenix.mtz.dump"),
            phenix_environment=installation.environment,
            phaser_data=args.phaser_data,
        )
        _remember_workspace(config, result.run_directory)
        save_config(config)
        if args.execute:
            phaser = execute_phaser(
                result.report_path,
                installation.executables["phenix.phaser"],
                environment=installation.environment,
                phenix_version=installation.version,
            )
    except (
        AutoMRInputError,
        ModelAssessmentError,
        ConfigError,
        PhenixDiscoveryError,
        PhaserExecutionError,
    ) as exc:
        print(f"AutoMR input error: {exc}", file=sys.stderr)
        return 2
    if args.execute:
        print(f"{phaser.status}: {phaser.message}")
        print("Phaser executed: yes")
        print(f"Run directory: {phaser.run_directory}")
        print(f"Phaser log: {phaser.log_path}")
        print(f"Report: {phaser.report_path}")
        if result.phosphate_summary:
            print(result.phosphate_summary)
        if phaser.solution_pdb:
            print(f"MR model: {phaser.solution_pdb}")
        if phaser.solution_mtz:
            print(f"MR reflections: {phaser.solution_mtz}")
        _open_phaser_view(args, phaser)
        return phaser.exit_code
    print(f"{result.status}: {result.message}")
    print("Phaser executed: no (preflight milestone)")
    print(f"Run directory: {result.run_directory}")
    print(f"Report: {result.report_path}")
    if result.phosphate_summary:
        print(result.phosphate_summary)
    if result.generated_config:
        print(f"Generated: {dataset / 'nasolve.txt'}")
    return 0


def _postmr_results(args: argparse.Namespace) -> int:
    """``nasolve postmr RUN --history`` / ``--switch ID``."""
    from .postmr_history import PostMRHistoryError, history, switch_to

    try:
        run = _workspace_run(args.run, load_config())
        if args.switch:
            kept, restored = switch_to(run, args.switch)
        rows = history(run)
    except (ConfigError, PostMRHistoryError) as exc:
        print(f"PostMR results error: {exc}", file=sys.stderr)
        return 1
    if args.switch:
        print(_color(f"Current PostMR result: {restored['id']}", "32"))
        if kept is not None:
            print(f"Kept {kept['id']} in {run / 'PostMRHistory' / str(kept['id'])}")
        print()
    print(f"PostMR results of {run} (* current):")
    if not rows:
        print("  none")
    for row in rows:
        created = str(row.get("postmr_created_utc") or "")[:16].replace("T", " ") or "no PostMR record"
        model = row.get("merged_model") or row.get("starting_model") or "-"
        rounds = int(row.get("autorefine_rounds") or 0)
        refine = (f"AutoRefine {rounds} round{'s' if rounds != 1 else ''}, current "
                  f"{row.get('current_checkpoint')}" if rounds else "no AutoRefine rounds")
        metrics = row.get("current_metrics") or {}
        if rounds and isinstance(metrics, dict) and metrics.get("r_free") is not None:
            refine += f" (Rwork {metrics.get('r_work'):.3f} / Rfree {metrics.get('r_free'):.3f})"
        fields = row.get("fields") or {}
        marker = "*" if row.get("current") else " "
        print(f"{marker} {row.get('id') or '(unnumbered)'}  {created}  from {model}  {refine}  "
              f"[{fields.get('stage')} {fields.get('status')}]")
    others = [row["id"] for row in rows if not row.get("current") and row.get("id")]
    if others:
        print("Switch with: ./nasolve postmr " + shlex.quote(str(run)) + f" --switch {others[-1]}")
    return 0


def _postmr(args: argparse.Namespace) -> int:
    if args.history or args.switch:
        return _postmr_results(args)
    try:
        config = load_config()
        run = _workspace_run(args.run, config)
        phenix = discover_phenix(config, explicit=args.phenix_root)
        if args.phenix_root is None:
            remember_phenix(config, phenix)
        coot = None
        try:
            coot = discover_coot(config, explicit=args.coot)
        except CootDiscoveryError:
            if args.coot:
                raise
        else:
            remember_coot(config, coot)
        save_config(config)
        result = prepare_postmr(
            run,
            phenix.executables["phenix.ready_set"],
            coot_executable=coot.executable if coot else None,
            environment=phenix.environment,
            allow_mr_review=args.allow_mr_review,
            tfz_override=args.tfz_override,
            modified_pairs_only=args.modified_pairs_only,
            no_narestraints=args.no_narestraints,
            force_overwrite=args.force_overwrite,
            allow_unreviewed_backbone=args.allow_unreviewed_backbone,
            use_merged_model=not args.original_model,
            merged_model=args.model,
        )
    except (
        ConfigError,
        CootDiscoveryError,
        PhenixDiscoveryError,
        PostMRPreparationError,
    ) as exc:
        print(f"PostMR preparation error: {exc}", file=sys.stderr)
        return 2
    print(f"{result.status}: {result.message}")
    if result.kept_as:
        print(_color(f"Kept the previous PostMR result as {result.kept_as} "
                     f"({result.run_directory / 'PostMRHistory' / result.kept_as}: "
                     + ", ".join(result.kept) + "); go back with: ./nasolve postmr "
                     + shlex.quote(str(result.run_directory)) + f" --switch {result.kept_as}", "33"))
    if result.tfz_override_record is not None:
        print(_color(tfz_override_warning(result.tfz_override_record), "33"))
    print(f"Run directory: {result.run_directory}")
    if result.input_model is not None:
        source = (
            "Phaser model with merged metal sites"
            if result.input_model_source == "metal-merged" else "Phaser model"
        )
        if result.merge_selected_by == MERGE_BY_OPTION:
            source += f", chosen with {MERGE_BY_OPTION}"
        print(f"Starting model: {result.input_model} ({source})")
        for warning in result.merge_warnings:
            print(_color(f"Warning: {warning}", "33"))
        if result.other_merges:
            print("Other merged models recorded (choose one with --model NAME): "
                  + ", ".join(result.other_merges))
    print(f"Prepared model: {result.model_path}")
    for site in result.metal_sites:
        print(
            f"Anomalous scatterer: {site['element']} {site['site']} {site['atom_name']} "
            "(AutoRefine refines its f' and f'')"
        )
    if result.anomalous_scatterer_phil is not None:
        print(f"Anomalous-scatterer PHIL for phenix.refine by hand: {result.anomalous_scatterer_phil}")
    print(f"ReadySet log: {result.readyset_log}")
    if result.narestraints_summary:
        print(result.narestraints_summary)
    for restraint in result.restraint_paths:
        print(f"Restraint: {restraint}")
    print(f"Report: {result.report_path}")
    try:
        run_report = json.loads((result.run_directory / "report.json").read_text(encoding="utf-8"))
        policy = requested_backbone_policy(run_report)
        pending = tuple(policy["experimental_passthrough_sites"])
    except (OSError, ValueError, BackboneError):
        pending = ()
    if pending:
        print(_color("WARNING: unreviewed non-standard backbone chemistry: " + ", ".join(pending), "33"))
        print("NASolve did not validate those linkage atoms. After refinement, run:")
        print("  " + shlex.join(["./nasolve", "backbone-review", str(result.run_directory)]))
    return 0


def _backbone_review(args: argparse.Namespace) -> int:
    try:
        config = load_config()
        run = _workspace_run(args.run, config)
        report = json.loads((run / "report.json").read_text(encoding="utf-8"))
        policy = requested_backbone_policy(report)
        sites = tuple(policy["experimental_passthrough_sites"])
        if not sites:
            print("No experimental backbone passthrough sites are recorded for this run.")
            return 0
        if not sys.stdin.isatty():
            raise ConfigError("backbone-review is interactive; run it in a terminal")
        print(_color("NON-STANDARD BACKBONE CHEMISTRY — REVIEW REQUIRED", "33"))
        print("Flagged site(s): " + ", ".join(sites))
        print("NASolve intentionally did not infer or validate their inter-residue linkage chemistry.")
        answer = input("Show the flagged result in Coot? [y/N]: " ).strip().casefold()
        if answer not in {"y", "yes"}:
            print("Review remains pending.")
            return 2
        coot = discover_coot(config, explicit=args.coot)
        remember_coot(config, coot)
        save_config(config)
        view = launch_coot_view(run, coot.executable)
        print(f"Opened {view.model_path} in Coot (PID {view.pid}).")
        print("Inspect the flagged backbone site(s) and maps, then return here.")
        confirm = input("Confirm that you reviewed the non-standard backbone chemistry? [y/N]: " ).strip().casefold()
        if confirm not in {"y", "yes"}:
            print("Review remains pending; passthrough provenance is unchanged.")
            return 2
        review_dir = run / "PostMR" / "BackboneReview"
        review_dir.mkdir(parents=True, exist_ok=True)
        number = 1
        while (review_dir / f"review_{number:03d}.json").exists():
            number += 1
        profile = resolve_view_profile(run)
        review_path = review_dir / f"review_{number:03d}.json"
        write_backbone_review(
            review_path, sites=sites, model=profile.model_path, run=run, reviewed=True
        )
        print(_color("Backbone review recorded as USER_REVIEWED.", "32"))
        print(f"Review record: {review_path}")
        print("Experimental passthrough provenance remains in the run report.")
        return 0
    except (ConfigError, CootDiscoveryError, CootViewError, BackboneError, OSError, ValueError) as exc:
        print(f"Backbone review error: {exc}", file=sys.stderr)
        return 2


def _autosol_metal(args: argparse.Namespace) -> int:
    """Metal-ion search right after Phaser; opens Coot when sites are found."""
    try:
        metals = parse_metals(args.metal)
        config = load_config()
        run = _workspace_run(args.run, config)
        phenix = discover_phenix(config, explicit=args.phenix_root)
        if args.phenix_root is None:
            remember_phenix(config, phenix)
            save_config(config)
        autosol_executable = phenix.executables.get("phenix.autosol")
        mtz_dump_executable = phenix.executables.get("phenix.mtz.dump")
        if autosol_executable is None:
            raise AutoSolPreparationError(
                "The discovered Phenix installation has no phenix.autosol executable"
            )
        if mtz_dump_executable is None:
            raise AutoSolPreparationError("The metal search requires phenix.mtz.dump")
        # Coot builds the AutoMR-requested residues before AutoSol. A missing
        # Coot is reported by the search only when there is something to build.
        coot_executable = None
        if not args.original_model:
            try:
                coot = discover_coot(config, explicit=args.coot)
                remember_coot(config, coot)
                save_config(config)
                coot_executable = coot.executable
            except (ConfigError, CootDiscoveryError):
                coot_executable = None
        result = execute_metal_search(
            run,
            autosol_executable,
            mtz_dump_executable,
            metals,
            partial_model_rmsd=(
                DEFAULT_PARTIAL_MODEL_RMSD if args.rmsd is None else args.rmsd
            ),
            allow_mr_review=args.allow_mr_review,
            tfz_override=args.tfz_override,
            sequence_file=args.sequence,
            build_requested_residues=not args.original_model,
            coot_executable=coot_executable,
            environment=phenix.environment,
        )
    except (AutoSolPreparationError, ConfigError, PhenixDiscoveryError) as exc:
        print(f"AutoSol metal search error: {exc}", file=sys.stderr)
        return 2
    print(f"{result.status}: {result.message}")
    if result.tfz_override_record is not None:
        print(_color(tfz_override_warning(result.tfz_override_record), "33"))
    print(f"Metals searched: {', '.join(result.metals)}")
    print(f"Partial-model RMSD: {result.partial_model_rmsd:g} A")
    try:
        record = json.loads(result.report_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        record = {}
    partial = record.get("partial_model") if isinstance(record.get("partial_model"), dict) else {}
    if partial.get("source"):
        print(f"Partial model: {partial['source']}")
    for change in result.mutations:
        print(f"  {change['site']} {change['before']} -> {change['after']}")
    if result.partial_model is not None and result.partial_model != result.phaser_model:
        print(f"  built model: {result.partial_model}")
    try:
        record = json.loads(result.report_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        record = {}
    if record.get("sequence_source"):
        print(f"Sequence: {record['sequence_source']}")
    for warning in record.get("sequence_warnings") or ():
        print(f"Sequence warning: {warning}")
    print(f"AutoMR run: {result.run_directory}")
    print(f"Metal-search folder: {result.output_directory}")
    print(f"AutoSol log: {result.log_path}")
    for site in result.sites:
        near = ", ".join(
            f"{item['chain']}:{item['residue_number']} {item['residue_name']} "
            f"{item['atom_name']} {float(item['distance']):.2f} A"
            for item in site["nearest_residues"]  # type: ignore[union-attr]
        )
        print(
            f"  site {site['index']}: {site['element']} occupancy "
            f"{float(site['occupancy']):.2f}; nearest {near or 'no model atoms'}"
        )
    print(f"Report: {result.report_path}")
    if result.status != METAL_FOUND:
        print("Continue with 'nasolve postmr' as usual; nothing was added to the model.")
        return 0
    if result.heavy_atom_model is not None:
        print(f"Heavy-atom model: {result.heavy_atom_model}")
    print(f"Phaser model: {result.phaser_model}")
    print(f"Phaser map: {result.phaser_map}")
    later = f"Open later with: nasolve show {result.output_directory}"
    if args.no_coot:
        print(later)
        return 0
    try:
        coot = discover_coot(config, explicit=args.coot)
        remember_coot(config, coot)
        save_config(config)
        view = launch_coot_view(result.output_directory, coot.executable, stage="metal")
    except (ConfigError, CootDiscoveryError, CootViewError) as exc:
        print(f"Coot view error: {exc}", file=sys.stderr)
        print(later)
        return 0
    print(
        f"Opened Coot (PID {view.pid}) with the "
        + ("Phaser model" if result.partial_model in (None, result.phaser_model)
           else "partial model (AutoMR residues built in)")
        + ", AutoSol sites and Phaser map"
    )
    print(f"Coot log: {view.log_path}")
    _print_metal_merge_hint(view.metal_merge)
    return 0


def _autosol(args: argparse.Namespace) -> int:
    if args.metal:
        return _autosol_metal(args)
    if (args.rmsd is not None or args.allow_mr_review or args.tfz_override or args.no_coot
            or args.sequence or args.original_model):
        print(
            "AutoSol error: --rmsd, --allow-mr-review, --tfz-override, --sequence, "
            "--original-model and --no-coot apply only to the metal search; add --metal ELEMENT",
            file=sys.stderr,
        )
        return 2
    try:
        config = load_config()
        run = _workspace_run(args.run, config)
        phenix = discover_phenix(config, explicit=args.phenix_root)
        if args.phenix_root is None:
            remember_phenix(config, phenix)
            save_config(config)
        autosol_executable = phenix.executables.get("phenix.autosol")
        mtz_dump_executable = phenix.executables.get("phenix.mtz.dump")
        if autosol_executable is None:
            raise AutoSolPreparationError(
                "The discovered Phenix installation has no phenix.autosol executable"
            )
        if mtz_dump_executable is None:
            raise AutoSolPreparationError(
                "AutoSol validation requires phenix.mtz.dump"
            )
        result = execute_autosol(
            run,
            autosol_executable,
            mtz_dump_executable,
            environment=phenix.environment,
        )
    except (
        AutoSolPreparationError,
        ConfigError,
        PhenixDiscoveryError,
    ) as exc:
        print(f"AutoSol preparation error: {exc}", file=sys.stderr)
        return 2
    print(f"{result.status}: {result.message}")
    print(f"Run directory: {result.run_directory}")
    print(f"AutoSol log: {result.log_path}")
    if result.heavy_atom_model:
        print(f"Heavy-atom model: {result.heavy_atom_model}")
    if result.refinement_data:
        print(f"Refinement data: {result.refinement_data}")
    if result.matched_distance is not None:
        print(f"Matched HA distance: {result.matched_distance:.3f} A")
    if result.status != "AUTOSOL_READY":
        print("Refinement continuation: yes, without automatically approved AutoSol phases")
    print(f"Report: {result.report_path}")
    return 0


def _color(text: str, code: str) -> str:
    if not sys.stdout.isatty() or "NO_COLOR" in os.environ:
        return text
    return f"\033[{code}m{text}\033[0m"


def _status_text(status: str, *, current: bool = False) -> str:
    colors = {
        "READY": "32",
        "SUCCESS": "32",
        "USER_APPROVED": "32",
        "REVIEW": "33",
        "FAILED": "31",
    }
    marker = _color(">", "36") if current else " "
    return f"{marker} {_color(status, colors.get(status, '0'))}"


def _format_metric(value: object, digits: int = 3) -> str:
    return f"{value:.{digits}f}" if isinstance(value, (int, float)) else "—"


def _autorefine(args: argparse.Namespace) -> int:
    try:
        config = load_config()
        run = _workspace_run(args.run, config)
        phenix = discover_phenix(config, explicit=args.phenix_root)
        if args.phenix_root is None:
            remember_phenix(config, phenix)
            save_config(config)
        mtz_dump = phenix.executables.get("phenix.mtz.dump")
        if mtz_dump is None:
            raise AutoRefineError("AutoRefine requires phenix.mtz.dump")

        def progress(checkpoint_id: str, log_path: Path) -> None:
            print(f"AutoRefine {checkpoint_id} started; full output: {log_path}")
            print(f"Watch it in Coot while it runs: nasolve show {shlex.quote(str(run))} --live "
                  "(a snapshot after every macro-cycle)", flush=True)

        result = execute_autorefine(
            run,
            phenix.executables["phenix.refine"],
            mtz_dump,
            phenix_version=phenix.version,
            environment=phenix.environment,
            from_checkpoint=args.from_checkpoint,
            recipe=args.recipe,
            macro_cycles=args.cycles,
            user_restraints=args.restraints,
            coordination=args.coordination,
            coordination_geometry=args.geometry,
            start_model=args.model,
            fix_xyz=args.fix_xyz,
            progress=progress,
            live_report=lambda line: print(line, flush=True),
            name=args.name,
        )
    except (AutoRefineError, ConfigError, PhenixDiscoveryError) as exc:
        print(f"AutoRefine error: {exc}", file=sys.stderr)
        return 2
    status_color = (
        "32" if result.status == "AUTOREFINE_READY"
        else "33" if result.status in {"AUTOREFINE_REVIEW", "AUTOREFINE_ANOMALOUS_FALLBACK"}
        else "31"
    )
    print(f"\n{_color(result.status, status_color)}: {result.message}")
    print(f"Checkpoint: {result.checkpoint_id} (parent: {result.parent_checkpoint})")
    if getattr(result, "name", None):
        print(f"Name: {result.name} (use it as --from {shlex.quote(result.name)} or "
              f"nasolve show RUN --checkpoint {shlex.quote(result.name)})")
    print("Cycles: " + str(args.cycles))
    payload = json.loads(result.report_path.read_text(encoding="utf-8"))
    inputs = payload.get("inputs", {})
    refinement = payload.get("refinement", {})
    if isinstance(inputs, dict) and isinstance(refinement, dict):
        start = inputs.get("start_model")
        if isinstance(start, dict):
            print(f"Starting model: {start.get('source')} "
                  f"(instead of the model of {result.parent_checkpoint})")
        print("Target: Automatic")
        print("Observations: " + ",".join(inputs.get("observation_labels", [])))
        phase_labels = inputs.get("phase_labels", [])
        print("Phases: " + (",".join(phase_labels) if phase_labels else "none"))
        selections = refinement.get("anomalous_selections", [])
        print("Anomalous: " + ("; ".join(selections) if selections else "off"))
        for item in inputs.get("user_restraints") or []:
            if isinstance(item, dict):
                print(f"Extra restraints: {Path(str(item.get('copy'))).name} "
                      f"(copy of {item.get('source')})")
        for item in payload.get("fixed_xyz") or []:
            if isinstance(item, dict):
                shift = item.get("shift")
                print(f"Fixed in place: {item.get('atom')} "
                      + (f"(moved {shift:.3f} A)" if isinstance(shift, (int, float))
                         else "(not found in the refined model)"))
        coordination = inputs.get("metal_coordination")
        if isinstance(coordination, dict):
            for item in coordination.get("sites") or []:
                if isinstance(item, dict):
                    print(f"Coordination: {item.get('summary')}")
                    for warning in item.get("warnings") or []:
                        print(_color(f"  Warning: {warning}", "33"))
            for item in [*(coordination.get("inherited") or []), *(coordination.get("carried") or [])]:
                if isinstance(item, dict):
                    print(f"Coordination (kept from the parent checkpoint): {item.get('summary')}")
            for item in coordination.get("dropped") or []:
                if isinstance(item, dict):
                    print(f"Coordination dropped: {item.get('metal')} ({item.get('spec')})")
    stats = result.statistics
    print("\n                 Initial    Final")
    print(
        "Rwork           "
        f"{_format_metric(stats.get('initial_r_work')):>9}"
        f"{_format_metric(stats.get('r_work')):>9}"
    )
    print(
        "Rfree           "
        f"{_format_metric(stats.get('initial_r_free')):>9}"
        f"{_format_metric(stats.get('r_free')):>9}"
    )
    print(f"Rfree - Rwork   {'':>9}{_format_metric(stats.get('r_free_minus_r_work')):>9}")
    print(f"Clashscore      {'':>9}{_format_metric(stats.get('clashscore'), 2):>9}")
    bond = _format_metric(stats.get("bond_rmsd"), 3)
    angle = _format_metric(stats.get("angle_rmsd"), 2)
    print(f"Bond RMSD       {'':>9}{(bond + ' A') if bond != '—' else bond:>9}")
    print(f"Angle RMSD      {'':>9}{(angle + ' deg') if angle != '—' else angle:>9}")
    anomalous_stats = stats.get("anomalous_scatterers")
    if isinstance(anomalous_stats, list) and anomalous_stats:
        print("\nAnomalous-scatterer strength:")
        for item in anomalous_stats:
            if not isinstance(item, dict):
                continue
            label = f"{item.get('site')} {item.get('atom_name')} ({item.get('element')})"
            wavelength = _format_metric(item.get("wavelength"), 6)
            refined_fdp = _format_metric(item.get("refined_f_double_prime"), 3)
            calculated_fdp = _format_metric(item.get("calculated_f_double_prime"), 3)
            occupancy = _format_metric(item.get("model_occupancy"), 3)
            apparent = _format_metric(item.get("apparent_anomalous_occupancy"), 3)
            b_factor = _format_metric(item.get("b_factor"), 2)
            expected_at_occ = _format_metric(
                item.get("calculated_f_double_prime_at_occupancy"), 3
            )
            source = item.get("wavelength_source")
            origin = f" (from {source})" if isinstance(source, str) and wavelength != "—" else ""
            print(f"  {label}: wavelength {wavelength} A{origin}")
            print(f"    f'' refined {refined_fdp}; calculated {calculated_fdp} e-")
            print(
                f"    occupancy {occupancy}; calculated f'' x occupancy "
                f"{expected_at_occ}; apparent anomalous occupancy {apparent}"
            )
            resolution = item.get("resolution_limit")
            if isinstance(resolution, (int, float)):
                expected_edge = _format_metric(
                    item.get("calculated_contribution_at_resolution_limit"), 3
                )
                refined_edge = _format_metric(
                    item.get("refined_contribution_at_resolution_limit"), 3
                )
                print(
                    f"    B {b_factor} A^2; at {resolution:.3f} A: "
                    f"calculated {expected_edge}, refined {refined_edge} e-"
                )
    series = stats.get("cycle_series")
    if isinstance(series, list) and series:
        work_trend = " -> ".join(
            _format_metric(item.get("r_work"))
            for item in series if isinstance(item, dict)
        )
        free_trend = " -> ".join(
            _format_metric(item.get("r_free"))
            for item in series if isinstance(item, dict)
        )
        print(f"\nRwork trend: {work_trend}")
        print(f"Rfree trend: {free_trend}")
    diagnostics = stats.get("diagnostics")
    if isinstance(diagnostics, list) and diagnostics:
        print("\nActionable Phenix messages:")
        for message in diagnostics[:5]:
            print(f"  - {message}")
        if len(diagnostics) > 5:
            print(f"  - {len(diagnostics) - 5} more in the full log")
    if result.model_path:
        print(f"\nRefined model: {result.model_path}")
    if result.model_cif:
        print(f"Refined model mmCIF: {result.model_cif}")
    if result.reflection_cif:
        print(f"Reflections mmCIF: {result.reflection_cif}")
    if result.map_coefficients:
        print(f"Map coefficients: {result.map_coefficients}")
    print(f"Full log: {result.log_path}")
    print(f"Report: {result.report_path}")
    if result.selected_as_current:
        print(_color("Current checkpoint updated.", "32"))
    else:
        print("Current checkpoint unchanged.")
    if result.model_path is None:
        # phenix.refine stopped before writing a model: nothing for Coot.
        print("Nothing to inspect: phenix.refine stopped before writing a model.")
        print("See the full log and report above.")
        return result.exit_code
    try:
        resolve_view_profile(result.run_directory, checkpoint=result.checkpoint_id)
    except CootViewError as exc:
        print(f"Model/map inspection unavailable for this result: {exc}")
        print("See the full log and report above.")
    else:
        print("Inspect: " + shlex.join([
            "./nasolve", "show", str(result.run_directory),
            "--checkpoint", result.checkpoint_id,
        ]))
    if result.exit_code == 0:
        try:
            run_report = json.loads((run / "report.json").read_text(encoding="utf-8"))
            backbone_policy = requested_backbone_policy(run_report)
            pending_backbone = tuple(backbone_policy["experimental_passthrough_sites"])
        except (OSError, ValueError, BackboneError):
            pending_backbone = ()
        if pending_backbone:
            print()
            print(_color("NON-STANDARD BACKBONE CHEMISTRY — REVIEW REQUIRED", "33"))
            print("Flagged site(s): " + ", ".join(pending_backbone))
            if sys.stdin.isatty():
                # Review is deliberately advisory to refinement status: declining inspection
                # leaves a persistent warning but does not turn a successful refinement into
                # a failed crystallographic run.
                _backbone_review(argparse.Namespace(run=run, coot=None))
            else:
                print("Interactive Coot review was not possible in this session. Run:")
                print("  " + shlex.join(["./nasolve", "backbone-review", str(run)]))
    return result.exit_code


def _refine_doctor(args: argparse.Namespace) -> int:
    try:
        config = load_config()
        run = _workspace_run(args.run, config)
        phenix = discover_phenix(config, explicit=args.phenix_root)
        if args.phenix_root is None:
            remember_phenix(config, phenix)
            save_config(config)
        mtz_dump = phenix.executables.get("phenix.mtz.dump")
        if mtz_dump is None:
            raise RefineDoctorError("Refine Doctor requires phenix.mtz.dump")

        def progress(recipe: str, checkpoint: str, log_path: Path) -> None:
            short_recipe = recipe.rsplit("/", 1)[-1]
            print(
                _color(f"Refine Doctor: {short_recipe} -> {checkpoint}", "36")
                + f"; full output: {log_path}"
            )

        result = execute_refine_doctor(
            run,
            phenix.executables["phenix.refine"],
            mtz_dump,
            phenix_version=phenix.version,
            environment=phenix.environment,
            from_checkpoint=args.from_checkpoint,
            macro_cycles=args.cycles,
            max_trials=args.max_trials,
            progress=progress,
        )
    except (RefineDoctorError, ConfigError, PhenixDiscoveryError) as exc:
        print(f"Refine Doctor error: {exc}", file=sys.stderr)
        return 2
    colors = {
        "REFINE_DOCTOR_GOOD_ENOUGH": "32",
        "REFINE_DOCTOR_RECOMMEND": "36",
        "REFINE_DOCTOR_REVIEW": "33",
        "REFINE_DOCTOR_FLAG_REPAIR_REQUIRED": "31",
    }
    print(f"\n{_color(result.status, colors.get(result.status, '0'))}: {result.message}")
    print(f"Source checkpoint: {result.source_checkpoint}")
    print(
        "Current checkpoint: preserved"
        if result.current_checkpoint_preserved else "Current checkpoint: CHANGED"
    )
    details = result.audit.details
    free_groups = details.get("free_independent_groups")
    fraction = details.get("free_fraction")
    fraction_text = f"{100 * fraction:.1f}%" if isinstance(fraction, (int, float)) else "—"
    print(
        f"Free-R audit: {result.audit.status}; independent free groups "
        f"{free_groups if isinstance(free_groups, int) else '—'} ({fraction_text})"
    )
    for warning in result.audit.warnings:
        print(f"  - {warning}")

    if result.benchmark:
        print("\nStored anomalous benchmark:")
        for item in result.benchmark:
            print(
                f"  {item.get('site')} {item.get('atom_name')}: "
                f"f'' refined {_format_metric(item.get('refined_f_double_prime'))}; "
                f"calculated {_format_metric(item.get('calculated_f_double_prime'))}; "
                f"occupancy {_format_metric(item.get('model_occupancy'))}; "
                f"B {_format_metric(item.get('b_factor'), 2)} A^2 "
                f"[{item.get('source_checkpoint')}]"
            )

    payload = json.loads(result.report_path.read_text(encoding="utf-8"))
    inspection_id = payload.get("inspection_checkpoint")
    triage = payload.get("triage")
    if isinstance(triage, dict):
        print(f"\nTriage: {triage.get('stop_reason')}; {len(result.trials)}/{triage.get('max_trials')} trials")
        for item in triage.get("recipes", []):
            if isinstance(item, dict) and item.get("state") in {"skipped", "failed"}:
                print(f"  {item['state']}: {item.get('recipe')}: {item.get('reason')}")
    candidates = payload.get("candidates")
    if isinstance(candidates, list) and candidates:
        print("\nCheckpoint    Rwork   Rfree     Gap  Recipe")
        for item in candidates:
            if not isinstance(item, dict):
                continue
            marker = ">" if item.get("checkpoint") == result.recommended_checkpoint else " "
            print(
                f"{marker} {str(item.get('checkpoint')):<11} "
                f"{_format_metric(item.get('r_work')):>6} "
                f"{_format_metric(item.get('r_free')):>7} "
                f"{_format_metric(item.get('r_free_minus_r_work')):>7}  "
                f"{item.get('recipe')}"
            )
    print(f"\nRecommendation: {result.recommendation}")
    if not result.recommended_checkpoint and isinstance(inspection_id, str):
        print("Candidate for inspection only (no automatic recommendation):")
        print(f"  nasolve show {shlex.quote(str(result.run_directory))} --checkpoint {shlex.quote(inspection_id)}")
    if isinstance(triage, dict):
        for action in triage.get("next_actions", []):
            print(f"  Next: {action}")
    if result.recommended_checkpoint:
        inspect_command = shlex.join([
            "nasolve", "show", str(result.run_directory),
            "--checkpoint", result.recommended_checkpoint,
        ])
        select_command = shlex.join([
            "nasolve", "checkpoints", "use", str(result.run_directory),
            result.recommended_checkpoint,
        ])
        print(
            "Select after map/model inspection: "
            + select_command
        )
    print(f"Free-R audit log: {result.audit.log_path}")
    print(f"Report: {result.report_path}")
    if result.recommended_checkpoint:
        if sys.stdin.isatty():
            while True:
                try:
                    answer = input(
                        f"\nUse {result.recommended_checkpoint} as the current checkpoint? "
                        "[y/N/i=inspect]: "
                    ).strip().casefold()
                except (EOFError, KeyboardInterrupt):
                    print()
                    answer = "n"
                if answer in {"i", "inspect"}:
                    view_status = _show(argparse.Namespace(
                        target=result.run_directory, dataset=None, stage=None,
                        checkpoint=result.recommended_checkpoint, coot=None,
                    ))
                    if view_status == 0:
                        print("Inspect the model and maps in Coot, then return here to enter y or n.")
                    else:
                        print("Inspection could not open. Retry with i, or inspect later:")
                        print(f"  {inspect_command}")
                    continue
                if answer in {"y", "yes"}:
                    try:
                        selected = select_checkpoint(
                            result.run_directory, result.recommended_checkpoint
                        )
                    except CheckpointError as exc:
                        print(f"Checkpoint error: {exc}", file=sys.stderr)
                        return 2
                    print(_color(f"Current checkpoint: {selected.checkpoint_id}", "36"))
                    break
                if answer in {"", "n", "no"}:
                    print("Current checkpoint unchanged.")
                    print("Inspect without selecting:")
                    print(f"  {inspect_command}")
                    print("Select later:")
                    print(f"  {select_command}")
                    print("Return to the diagnosed source if needed:")
                    print("  " + shlex.join([
                        "nasolve", "checkpoints", "use", str(result.run_directory),
                        result.source_checkpoint,
                    ]))
                    break
                print("Please enter y, n, or i.")
        else:
            print("Inspect without selecting:")
            print(f"  {inspect_command}")
            print("Select later:")
            print(f"  {select_command}")
    return result.exit_code


def _checkpoints(args: argparse.Namespace) -> int:
    try:
        config = load_config()
        if args.checkpoint_action == "use":
            if args.checkpoint is None:
                explicit_run = None
                checkpoint = args.run_or_checkpoint
            else:
                explicit_run = Path(args.run_or_checkpoint)
                checkpoint = args.checkpoint
        else:
            explicit_run = args.run
            checkpoint = None
        run = _workspace_run(explicit_run, config)
        if args.checkpoint_action == "list":
            records, current, bookmarks = list_checkpoints(run)
            names_by_id: dict[str, list[str]] = {}
            for name, target in bookmarks.items():
                names_by_id.setdefault(target, []).append(name)
            print("  Status         Checkpoint   Parent        Rwork/Rfree    Recipe")
            for record in records:
                marker = _status_text(
                    record.status, current=record.checkpoint_id == current
                )
                values = (
                    f"{_format_metric(record.metrics.get('r_work'))}/"
                    f"{_format_metric(record.metrics.get('r_free'))}"
                )
                aliases = names_by_id.get(record.checkpoint_id, [])
                label = f" [{', '.join(aliases)}]" if aliases else ""
                print(
                    f"{marker} {record.checkpoint_id:<12} "
                    f"{(record.parent or '—'):<13} {values:<14} "
                    f"{record.recipe}{label}"
                )
            return 0
        if args.checkpoint_action == "add":
            record = add_checkpoint(
                run,
                name=args.name,
                model=args.model,
                reflections=args.mtz,
                parent=args.from_checkpoint,
            )
            action = "Imported" if args.model else "Bookmarked"
            print(f"{action}: {args.name} -> {record.checkpoint_id}")
            if args.model:
                print("Status: REVIEW (select explicitly after inspection)")
            return 0
        if args.checkpoint_action == "use":
            assert isinstance(checkpoint, str)
            record = select_checkpoint(run, checkpoint)
            print(_color(f"Current checkpoint: {record.checkpoint_id}", "36"))
            print(f"Status: {record.status}")
            print(f"Model: {record.model}")
            return 0
    except (CheckpointError, ConfigError) as exc:
        print(f"Checkpoint error: {exc}", file=sys.stderr)
        return 2
    return 2


def _show(args: argparse.Namespace) -> int:
    try:
        config = load_config()
        if args.target is None:
            run = _workspace_run(None, config)
        else:
            dataset = args.dataset
            if str(args.target).casefold() == "last" and dataset is None:
                dataset = _workspace_dataset(
                    None, config, current_directory_fallback=False
                )
            run = resolve_run(
                args.target,
                dataset,
                active_dataset=(
                    Path(config.workspace.dataset) if config.workspace.dataset else None
                ),
            )
        coot = discover_coot(config, explicit=args.coot)
        remember_coot(config, coot)
        save_config(config)
        result = launch_coot_view(
            run,
            coot.executable,
            stage=args.stage,
            checkpoint=args.checkpoint,
            live=getattr(args, "live", False),
        )
    except (ConfigError, CootDiscoveryError, CootViewError) as exc:
        print(f"Coot view error: {exc}", file=sys.stderr)
        return 2
    if getattr(result, "live", None) is not None:
        print(f"Opened the live view of {result.checkpoint_id} in run: {result.run_directory}")
        print(f"Showing: {result.source}")
        print(f"Snapshot model: {result.model_path}")
        print(f"Snapshot maps (2mFo-DFc, mFo-DFc): {result.map_path}")
        for extra in result.extra_model_paths:
            print(f"Start model: {extra}")
        print("In Coot: NASolve live > Load latest snapshot shows the newest macro-cycle. "
              "Snapshots have no anomalous map; open the finished round with nasolve show for it.")
        print(f"Coot log: {result.log_path}")
        print(f"PID: {result.pid}")
        return 0
    print(f"Opened {result.stage} in run: {result.run_directory}")
    print(f"Model source: {result.source}")
    print(f"Model: {result.model_path}")
    print(f"Map source: {result.map_source}")
    print(f"Map: {result.map_path}")
    print("Anomalous map: Coot will also open ANOM/PANOM (or ANOM/PHANOM) at 3 sigma when present")
    for extra in result.extra_model_paths:
        print(f"Additional model: {extra}")
    print(f"Coot working directory: {result.working_directory}")
    print(f"Coot log: {result.log_path}")
    print(f"PID: {result.pid}")
    _print_metal_merge_hint(result.metal_merge)
    return 0


def _relative_to(path: Path | None, root: Path) -> str:
    if path is None:
        return "none"
    try:
        return str(path.relative_to(root))
    except ValueError:
        return str(path)


def _autofdp_files(files: list[Path]) -> tuple[Path, Path]:
    """The model and the MTZ, given in either order."""
    from .autofdp import MODEL_SUFFIXES, AutoFDPError

    models = [path for path in files if path.suffix.lower() in MODEL_SUFFIXES]
    mtzs = [path for path in files if path.suffix.lower() == ".mtz"]
    if len(files) != 2 or len(models) != 1 or len(mtzs) != 1:
        raise AutoFDPError(
            "Give one model (.pdb) and one reflection file (.mtz), not "
            + " and ".join(path.name for path in files)
        )
    return models[0], mtzs[0]


def _print_autofdp_plan(plan) -> None:
    reflections = plan.reflections
    print("AutoFDP inputs")
    source = plan.source
    if source is not None:
        about = ", ".join(value for value in (source.checkpoint, source.status) if value)
        print(f"  AutoRefine round: {source.directory}" + (f" ({about})" if about else ""))
    print(f"  Model: {plan.model}")
    print(f"  MTZ: {reflections.mtz}")
    print(
        f"  Observations: {','.join(reflections.observation_labels)}; Free-R "
        f"{reflections.free_r_label} (test value {reflections.free_r_test_value})"
    )
    print(
        f"  Wavelength: {reflections.wavelength:g} A "
        f"({reflections.wavelength_source.get('method')})"
    )
    warning = reflections.wavelength_source.get("warning")
    if warning:
        print(f"  Warning: {warning}")
    for path in plan.restraints:
        print(f"  Restraints: {path}")
    for warning in plan.warnings:
        print(f"  Warning: {warning}")
    theory = "; ".join(
        f"{element} f' {values['f_prime']:.2f}, f'' {values['f_double_prime']:.2f} "
        f"({values['source']})"
        for element, values in plan.theory.items()
    )
    print(f"  Theory: {theory}")
    print("\nAutoFDP step 1: metal B factors from neighbouring nucleotides")
    for site in plan.b_start.sites:
        occupancy = f"{site.occupancy:.2f}" if site.nudge is None else (
            f"{site.occupancy:.2f} -> {site.occupancy_start:.2f} (--nudge {site.nudge:g})")
        print(
            f"  {site.site} {site.atom_name} ({site.element}), occupancy "
            f"{occupancy}: B {site.b_before:.2f} -> {site.b_after:.2f}"
        )
        if site.neighbour_b is not None:
            print(f"    {site.neighbour_b.method}:")
            for item in site.neighbour_b.neighbours:
                print(
                    f"      {item.residue} {item.residue_name}  mean B {item.mean_b:.2f}"
                    f"  ({item.atoms} atoms, closest {item.contact})"
                )
        elif site.b_source == "model":
            print("    kept the model's B (--b-start model)")
        else:
            print("    set from --b-start")
    for warning in plan.b_start.warnings:
        print(f"Warning: {warning}")
    manual = plan.final_eff
    if manual is not None:
        given = "the AutoRefine round's .eff" if source is not None else "--final-eff"
        print(f"\nFinal round settings ({given}): {manual.source}")
        print("  model: " + (", ".join(manual.models) or "none named")
              + " -> replaced by AutoFDP's final_model.pdb")
        print("  reflections: " + ", ".join(manual.reflection_files))
        if manual.restraint_files:
            print("  restraints: " + ", ".join(manual.restraint_files))
        print(f"  extra parameter files: {len(manual.phil_files) - len(manual.job_phil_files)}")
        for name in manual.job_phil_files:
            print(f"  left out: {name} (a refinement job's own parameters, already in the .eff)")
        print("  strategy: " + (" ".join(manual.strategy) or "as phenix.refine's default")
              + ("  (group_anomalous will be unselected)" if "group_anomalous" in manual.strategy else ""))
        if manual.anomalous_groups:
            print("  its anomalous groups (" + "; ".join(manual.anomalous_groups)
                  + ") -> replaced by the metal sites, f' and f'' fixed")
        if manual.occupancy_exclusions:
            print("  occupancies held as in the .eff: " + "; ".join(manual.occupancy_exclusions))
        for warning in manual.warnings:
            print(f"  Warning: {warning}")


def _print_fdp_table(round_result) -> None:
    """Every site of one f'' round: occupancy, B, f', refined f'' and theory."""
    print(
        f"\n{'Site':<14}{'Occ':>6}{'B':>9}{'f-prime':>9}{'fdp':>9}"
        f"{'theory':>9}{'deviation':>11}"
    )
    for site in round_result.sites:
        refined = "none" if site.f_double_prime_refined is None else f"{site.f_double_prime_refined:.2f}"
        deviation = "n/a" if site.deviation is None else f"{site.deviation:+.2f}"
        occupancy = "-" if site.occupancy is None else f"{site.occupancy:.2f}"
        b_factor = "-" if site.b_factor is None else f"{site.b_factor:.2f}"
        verdict = (
            "" if site.within_acceptance is None
            else f"  within +/-{site.acceptance:.2f}" if site.within_acceptance
            else f"  outside +/-{site.acceptance:.2f}"
        )
        label = f"{site.site} {site.atom_name}"
        print(
            f"{label:<14}{occupancy:>6}{b_factor:>9}{site.f_prime:>9.2f}{refined:>9}"
            f"{site.f_double_prime_theory:>9.2f}{deviation:>11}{verdict}"
        )


def _print_fdp_round(result, max_iterations: int) -> None:
    """Print AutoFDP steps 2 and 3: every round's f'' against theory."""
    from .autofdp import STATUS_CONVERGED, STATUS_ROUND_DONE, acceptance_rule

    rounds = result.rounds or (result.round,)
    first = rounds[0]
    status_color = {STATUS_CONVERGED: "32", "AUTOFDP_REVIEW": "33"}.get(result.status, "31")
    readyset = result.readyset
    print(f"\nReadySet (no hydrogens): {readyset.mode}; atoms, coordinates and B unchanged")
    if readyset.curated_codes:
        print("  curated dictionaries given: " + ", ".join(readyset.curated_codes))
    print(
        "  restraints for phenix.refine: "
        + (", ".join(_relative_to(path, result.run_directory) for path in readyset.dictionaries)
           or "none needed")
    )
    print(
        f"\nAutoFDP step 2: f''-only round ({_relative_to(first.directory, result.run_directory)}, "
        f"{first.cycles} cycles; only the anomalous scatterers refined, f' fixed at "
        "theory, f'' from 0)"
    )
    print(f"R-work {_format_metric(first.r_work)}, R-free {_format_metric(first.r_free)}")
    _print_fdp_table(first)
    sources = sorted({f"{site.element} {site.theory_source}" for site in first.sites})
    print("Theory: " + "; ".join(sources))
    others = [site for site in first.sites if not site.calibrated]
    if others:
        print(
            "Also refined (metal sites left out with --site; B and occupancy not set): "
            + ", ".join(f"{site.site} {site.atom_name}" for site in others)
        )
    for warning in first.warnings:
        print(f"Warning: {warning}")

    rule = acceptance_rule(first.acceptance_absolute)
    print(f"Acceptance: refined f'' within {rule} of theory (each site's window in e- is in its row)")
    if first.status == STATUS_ROUND_DONE:
        print(
            "\nAutoFDP step 3: occupancy adjustment (one site at a time, furthest from theory "
            f"first; up to {max_iterations} adjustment(s) per site; same f''-only round each time)"
        )
        changed = {adjustment.round: adjustment for adjustment in result.adjustments}
        for number, round_result in enumerate(rounds[1:], start=2):
            adjustment = changed.get(number)
            site = next((item for item in round_result.sites
                         if adjustment and item.selection == adjustment.selection), None)
            line = f"  round_{number:03d}"
            if adjustment is not None:
                line += (
                    f"  {adjustment.site} {adjustment.atom_name}  occupancy "
                    f"{adjustment.occupancy_before:.2f} -> {adjustment.occupancy_after:.2f} "
                    f"({adjustment.method})"
                )
            if site is not None and site.f_double_prime_refined is not None:
                verdict = "within" if site.within_acceptance else "outside"
                line += (
                    f"  f'' {site.f_double_prime_refined:.2f} vs {site.f_double_prime_theory:.2f} "
                    f"({site.deviation:+.2f}, {verdict} +/-{site.acceptance:.2f})"
                )
            print(line)
            if adjustment is not None and adjustment.note:
                print(f"      {adjustment.note}")
            if round_result.status != STATUS_ROUND_DONE:
                print(f"      {round_result.message}")
            for warning in round_result.warnings:
                print(f"      Warning: {warning}")
        if not result.adjustments:
            if all(outcome.converged for outcome in result.outcomes):
                print(f"  every site already within {rule} of theory; no occupancy changed")
            for outcome in result.outcomes:
                if not outcome.converged:
                    print(f"  {outcome.site} {outcome.atom_name}: {outcome.reason}")
        elif result.outcomes:
            last = rounds[-1] if rounds[-1].status == STATUS_ROUND_DONE else rounds[-2]
            print(f"\nResult ({_relative_to(last.directory, result.run_directory)})")
            print(f"{'Site':<14}{'Occupancy':>14}{'fdp':>9}{'theory':>9}{'deviation':>11}")
            for outcome in result.outcomes:
                start = "-" if outcome.occupancy_start is None else f"{outcome.occupancy_start:.2f}"
                final = "-" if outcome.occupancy_final is None else f"{outcome.occupancy_final:.2f}"
                refined = ("none" if outcome.f_double_prime_refined is None
                           else f"{outcome.f_double_prime_refined:.2f}")
                deviation = "n/a" if outcome.deviation is None else f"{outcome.deviation:+.2f}"
                label = f"{outcome.site} {outcome.atom_name}"
                print(
                    f"{label:<14}{start + ' -> ' + final:>14}{refined:>9}"
                    f"{outcome.f_double_prime_theory:>9.2f}{deviation:>11}  {outcome.reason}"
                )
    if result.plan.final_eff is not None and result.final is None and result.final_model is None:
        print("\nAutoFDP final round: not run, because an f'' round failed")
    _print_final_round(result)
    print(f"\n{_color(result.status, status_color)}: {result.message}")
    if result.final_model is not None:
        print(f"Model with the final occupancies: {result.final_model}")
    print(f"Run folder: {result.run_directory}")


def _print_final_round(result) -> None:
    """The final round: metal sites held, R values, warnings."""
    final = result.final
    if final is None:
        return
    print(
        f"\nAutoFDP final round and B confirmation "
        f"({_relative_to(final.directory, result.run_directory)}, "
        f"settings of {result.plan.final_eff.source.name}; metal occupancy held, "
        "f' and f'' fixed)"
    )
    if result.status != "AUTOFDP_CONVERGED" and final.status == "AUTOFDP_FINAL_DONE":
        print("Not every site converged: each site kept its last occupancy and refined f'' "
              "in the final round")
    print(f"R-work {_format_metric(final.r_work)}, R-free {_format_metric(final.r_free)}")
    print(f"\n{'Site':<14}{'Occ':>6}{'f-prime':>9}{'fdp':>9}{'B before':>10}{'B after':>9}")
    for site in final.sites:
        occupancy = "-" if site.occupancy is None else f"{site.occupancy:.2f}"
        before = "-" if site.b_before is None else f"{site.b_before:.2f}"
        after = "-" if site.b_after is None else f"{site.b_after:.2f}"
        label = f"{site.site} {site.atom_name}"
        print(f"{label:<14}{occupancy:>6}{site.f_prime:>9.2f}{site.f_double_prime:>9.2f}"
              f"{before:>10}{after:>9}")
    for warning in final.warnings:
        print(f"Warning: {warning}")
    if final.model_path is not None:
        print(f"Final model: {final.model_path}")


def _open_final_view(args: argparse.Namespace, result) -> None:
    """Open the final round's model and maps; a Coot problem never fails the run."""
    final = result.final
    if final is None or final.model_path is None or final.map_coefficients is None:
        return
    if args.no_coot:
        print(f"Maps: {final.map_coefficients}")
        return
    try:
        config = load_config()
        coot = discover_coot(config, explicit=args.coot)
        remember_coot(config, coot)
        save_config(config)
        view = launch_coot_files(
            final.model_path,
            final.map_coefficients,
            coot.executable,
            working_directory=result.run_directory / "CootGUI",
            source=f"AutoFDP final round ({result.run_directory.name})",
            dictionaries=[Path(name) for name in result.plan.final_eff.restraint_files],
        )
    except (ConfigError, CootDiscoveryError, CootViewError) as exc:
        print(f"Coot view error: {exc}", file=sys.stderr)
        print(f"Maps: {final.map_coefficients}")
        return
    print(f"Opened Coot (PID {view.pid}) with {final.directory.name}/{view.model_path.name} "
          f"and {view.map_path.name}")
    print(f"Coot log: {view.log_path}")


def _autofdp(args: argparse.Namespace) -> int:
    """AutoFDP steps 1 to 3 from a model and an MTZ, and the optional final round."""
    from .autofdp import (
        STATUS_CONVERGED,
        STATUS_REVIEW,
        AutoFDPError,
        acceptance_windows_text,
        checked_acceptance_absolute,
        execute_autofdp,
        parse_b_start,
        parse_theory_overrides,
        plan_autofdp,
        read_autorefine_round,
    )

    if args.element:
        print("AutoFDP error: --element is not implemented yet", file=sys.stderr)
        return 2
    try:
        source = None
        final_eff = args.final_eff
        if len(args.inputs) == 1:
            if args.final_eff is not None:
                raise AutoFDPError(
                    "--final-eff cannot be given with an AutoRefine round: the round's "
                    "refined_NNN.eff is the final round's .eff"
                )
            source = read_autorefine_round(args.inputs[0])
            model, mtz, final_eff = source.model, source.mtz, source.eff
        else:
            model, mtz = _autofdp_files(list(args.inputs))
        b_start = parse_b_start(args.b_start)
        theory = parse_theory_overrides(args.theory)
        if args.cycles < 1:
            raise AutoFDPError("--cycles must be at least 1")
        acceptance_absolute = checked_acceptance_absolute(args.acceptance_absolute)
        if args.max_iterations < 0:
            raise AutoFDPError("--max-iterations must be 0 or more")
        if not (math.isfinite(args.occupancy_floor) and 0 < args.occupancy_floor < 1):
            raise AutoFDPError("--occupancy-floor must be above 0 and below 1")
        if args.coot is not None and args.no_coot:
            raise AutoFDPError("--coot and --no-coot cannot be combined")
        config = load_config()
        phenix = discover_phenix(config, explicit=args.phenix_root)
        if args.phenix_root is None:
            remember_phenix(config, phenix)
            save_config(config)
        refine = phenix.executables.get("phenix.refine")
        mtz_dump = phenix.executables.get("phenix.mtz.dump")
        ready_set = phenix.executables.get("phenix.ready_set")
        if refine is None or mtz_dump is None or ready_set is None:
            raise AutoFDPError(
                "AutoFDP requires phenix.refine, phenix.mtz.dump and phenix.ready_set"
            )
        plan = plan_autofdp(
            model, mtz, refine, mtz_dump,
            sites=tuple(args.site), b_start=b_start, theory_overrides=theory,
            wavelength=args.wavelength, restraints=tuple(args.cif),
            output_root=args.output, final_eff=final_eff, source=source,
            nudge=args.nudge, occupancy_floor=args.occupancy_floor,
            environment=phenix.environment,
        )
        _print_autofdp_plan(plan)
        if args.plan:
            print(
                "\nThen: ReadySet on the start model (no hydrogens) for the restraint "
                f"dictionaries, and one f''-only phenix.refine round of {args.cycles} cycles "
                "(every strategy off except the anomalous scatterers; f' fixed at theory, "
                f"f'' from 0), in a new run folder of {plan.output_root}; then up to "
                f"{args.max_iterations} occupancy adjustment(s) per site outside "
                f"{acceptance_windows_text(plan.theory, acceptance_absolute)}, "
                "one site at a time (furthest first), "
                f"with the same round after each (occupancy floor {args.occupancy_floor:g})"
            )
            if plan.final_eff is not None:
                print(
                    "After the f'' rounds: a final round with the settings of "
                    f"{plan.final_eff.source.name}, AutoFDP's final model, the metal "
                    "occupancies held and f'/f'' fixed at the calibrated values"
                )
            print("Plan only: no refinement was run and nothing was written.")
            return 0
        print(f"\nAutoFDP f'' rounds started ({args.cycles} cycles each)")
        result = execute_autofdp(
            plan, refine, ready_set,
            phenix_version=phenix.version, b_start=b_start, sites=tuple(args.site),
            cycles=args.cycles, acceptance_absolute=acceptance_absolute,
            max_iterations=args.max_iterations, occupancy_floor=args.occupancy_floor,
            environment=phenix.environment,
        )
    except (AutoFDPError, ConfigError, PhenixDiscoveryError) as exc:
        print(f"AutoFDP error: {exc}", file=sys.stderr)
        return 1
    _print_fdp_round(result, args.max_iterations)
    _open_final_view(args, result)
    print("Not implemented yet: the identity check. Partially implemented: the final "
          "round (--final-eff), which serves as the B confirmation.")
    if result.status == STATUS_CONVERGED:
        return 0
    return 2 if result.status == STATUS_REVIEW else 1


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "configure" and args.configure_target == "phenix":
        return _configure_phenix(args.path)
    if args.command == "configure" and args.configure_target == "coot":
        return _configure_coot(args.path)
    if args.command == "workspace":
        return _workspace(args)
    if args.command == "preset":
        return _preset(args)
    if args.command == "campaign":
        return _campaign(args)
    if args.command == "check":
        return _check(args.phenix_root)
    if args.command == "automr":
        return _automr(args)
    if args.command == "postmr":
        return _postmr(args)
    if args.command == "backbone-review":
        return _backbone_review(args)
    if args.command == "autosol":
        return _autosol(args)
    if args.command == "autorefine":
        return _autorefine(args)
    if args.command in {"refine-doctor", "refine_doctor"}:
        return _refine_doctor(args)
    if args.command == "autofdp":
        return _autofdp(args)
    if args.command == "checkpoints":
        return _checkpoints(args)
    if args.command == "show":
        return _show(args)
    return 2
