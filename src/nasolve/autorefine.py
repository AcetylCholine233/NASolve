"""Quiet, guarded Phenix refinement with immutable checkpoint lineage."""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Mapping, Sequence

from .ligand_profiles import is_modification_only, validate_model_phosphate_policy
from .live_refinement import LiveSnapshots, run_with_snapshots
from .phosphate import PhosphateError, requested_op3_sites
from .checkpoints import (
    CheckpointError,
    _inherited_paths_for_autorefine,
    append_checkpoint,
    check_new_bookmark,
    inherited_paths,
    initialize_registry,
    next_checkpoint_id,
    resolve_checkpoint,
)
from .metal_coordination import (
    AtomRef,
    CoordinationError,
    ModelAtom,
    coordination_phil,
    coordination_record,
    find_atom,
    parse_atom,
    parse_coordination,
    parse_geometry,
    plan_coordination,
    read_model_atoms,
)
from .model_assessment import file_sha256
from .phil_text import PhilSyntaxError
from .phil_text import scan as scan_phil
from .run_context import artifact_reference, resolve_artifact_path


class AutoRefineError(RuntimeError):
    """Raised when a guarded refinement cannot be prepared safely."""


@dataclass(frozen=True)
class ReflectionPlan:
    observation_labels: tuple[str, ...]
    free_r_label: str
    free_r_test_value: int
    anomalous: bool
    phase_labels: tuple[str, ...]
    phase_file: Path | None
    anomalous_fallback: bool
    fallback_is_error: bool
    resolution_limit: float | None
    # X-ray wavelength for calculated (Henke) f'/f''. The MTZ header of the
    # observations is the authority; a recorded AutoSol wavelength is used only
    # when the header has no usable one.
    wavelength: float | None = None
    wavelength_source: Mapping[str, object] = field(default_factory=dict)


@dataclass(frozen=True)
class ReflectionSelectorPolicy:
    """Version-gated Phenix reflection-array selection behavior."""

    phenix_version: str
    mode: str

    @property
    def use_data_manager(self) -> bool:
        if self.mode == DATA_MANAGER_FILE_SCOPED:
            return True
        if self.mode == LEGACY_EXPLICIT:
            return False
        raise AutoRefineError(f"Unsupported reflection-selector mode: {self.mode}")


@dataclass(frozen=True)
class AutoRefineResult:
    status: str
    message: str
    exit_code: int
    run_directory: Path
    round_directory: Path
    checkpoint_id: str
    parent_checkpoint: str
    report_path: Path
    log_path: Path
    model_path: Path | None
    model_cif: Path | None
    reflection_cif: Path | None
    map_coefficients: Path | None
    statistics: dict[str, object]
    selected_as_current: bool
    name: str | None = None   # --name: the round's checkpoint name (bookmark)


@dataclass(frozen=True)
class _VerifiedPhase:
    """An approved phase file and the identity verified before refinement."""

    path: Path
    sha256: str
    size: int
    identity: tuple[int, int, int, int, int]


ANOMALOUS_F_LABELS = ("F(+)", "SIGF(+)", "F(-)", "SIGF(-)")
MEAN_LABEL_SETS = (
    ("IMEAN", "SIGIMEAN"),
    ("F", "SIGF"),
    ("FP", "SIGFP"),
    ("I", "SIGI"),
)
HL_LABEL_SETS = (
    ("HLAM", "HLBM", "HLCM", "HLDM"),
    ("HLA", "HLB", "HLC", "HLD"),
    ("HL_A", "HL_B", "HL_C", "HL_D"),
)
FREE_R_LABELS = ("FreeR_flag", "R-free-flags", "FREE", "FreeR")
DATA_MANAGER_FILE_SCOPED = "data-manager-file-scoped"
LEGACY_EXPLICIT = "legacy-explicit"
_TERMINAL_GEOMETRY_REVIEW_SIGMA = 5.0
_GEO_ATOM = re.compile(r'pdb="\s*([^"]+?)\s*"')
_PHENIX_VERSION = re.compile(
    r"(?:Phenix\s+)?(\d+)\.(\d+)(?:\.(\d+))?"
    r"(?:[-._][A-Za-z0-9][A-Za-z0-9._-]*)?",
    re.I,
)


def reflection_selector_policy(phenix_version: str) -> ReflectionSelectorPolicy:
    """Choose only a reflection-selector mode validated for this Phenix family."""
    if not isinstance(phenix_version, str):
        raise AutoRefineError(
            "Phenix version is missing; NASolve will not guess selector support"
        )
    normalized = phenix_version.strip()
    match = _PHENIX_VERSION.fullmatch(normalized)
    if match is None:
        raise AutoRefineError(
            f"Could not interpret Phenix version {phenix_version!r}; NASolve will not "
            "guess reflection-selector support"
        )
    family = (int(match.group(1)), int(match.group(2)))
    if family == (1, 20):
        mode = LEGACY_EXPLICIT
    elif family in {(2, 1), (2, 2)}:
        # Phenix 2.2 exposes the same file-scoped selector schema.
        # Parameter acceptance is still checked by each run's preflight.
        mode = DATA_MANAGER_FILE_SCOPED
    else:
        raise AutoRefineError(
            f"Phenix {normalized} has no supported NASolve reflection-selector policy; "
            "supported families are 1.20.x, 2.1.x and 2.2.x"
        )
    return ReflectionSelectorPolicy(normalized, mode)


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _write_json(path: Path, payload: object) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _run_report(run: Path) -> dict[str, object]:
    try:
        report = json.loads((run / "report.json").read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise AutoRefineError(f"Could not read NASolve run report: {exc}") from exc
    if not isinstance(report, dict):
        raise AutoRefineError("NASolve run report is not a JSON object")
    if report.get("workflow") != "automr" or not isinstance(report.get("postmr"), Mapping):
        raise AutoRefineError("AutoRefine requires a completed NASolve PostMR run")
    return report


def _run_mtz_dump(
    path: Path,
    executable: Path,
    environment: Mapping[str, str] | None,
) -> str:
    try:
        completed = subprocess.run(
            [str(executable.expanduser().resolve()), str(path)],
            env=dict(environment) if environment is not None else None,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            check=False,
            timeout=120,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise AutoRefineError(f"Could not inspect reflection file {path}: {exc}") from exc
    if completed.returncode:
        raise AutoRefineError(f"phenix.mtz.dump failed for {path.name}")
    return completed.stdout


def _has_label(output: str, label: str) -> bool:
    return re.search(rf"(?<!\S){re.escape(label)}(?!\S)", output, re.I) is not None


def _first_label_set(output: str, candidates: Sequence[Sequence[str]]) -> tuple[str, ...] | None:
    for labels in candidates:
        if all(_has_label(output, label) for label in labels):
            return tuple(labels)
    return None


def _free_r_label(output: str) -> str:
    for label in FREE_R_LABELS:
        if _has_label(output, label):
            return label
    raise AutoRefineError(
        "Authoritative STARANISO reflections contain no recognized Free-R label; "
        "NASolve will not generate a new test set"
    )


def _resolution_limit(output: str) -> float | None:
    match = re.search(
        r"Resolution range:\s*([0-9]+(?:\.[0-9]+)?)\s+([0-9]+(?:\.[0-9]+)?)",
        output,
        re.I,
    )
    if match is None:
        return None
    return min(float(match.group(1)), float(match.group(2)))


def _anomalous_candidates(report: Mapping[str, object]) -> list[dict[str, object]]:
    """Nucleotide heavy atoms plus metal ions recorded by PostMR."""
    postmr = report.get("postmr")
    anomalous = postmr.get("anomalous") if isinstance(postmr, Mapping) else None
    if not isinstance(anomalous, Mapping):
        return []
    result: list[dict[str, object]] = []
    for key in ("candidates", "metal_sites"):
        values = anomalous.get(key)
        if isinstance(values, list):
            result.extend(dict(item) for item in values if isinstance(item, Mapping))
    return result


def with_postmr_metal_sites(report: dict[str, object], run: Path) -> dict[str, object]:
    """Add metal anomalous scatterers for PostMR runs made before metal detection.

    Newer PostMR reports always carry ``anomalous.metal_sites`` (possibly
    empty). For older ones the PostMR prepared model is scanned the same way,
    in memory only: the frozen PostMR record is not rewritten.
    """
    postmr = report.get("postmr")
    anomalous = postmr.get("anomalous") if isinstance(postmr, Mapping) else None
    if not isinstance(anomalous, Mapping) or "metal_sites" in anomalous:
        return report
    model = resolve_artifact_path(postmr.get("prepared_model"), run)  # type: ignore[union-attr]
    if model is None:
        return report
    expected = postmr.get("prepared_sha256")  # type: ignore[union-attr]
    if isinstance(expected, str) and file_sha256(model) != expected.casefold():
        raise AutoRefineError("The PostMR prepared model changed after PostMR")
    from .postmr import PostMRPreparationError, scan_metal_anomalous_sites

    try:
        sites, _, _ = scan_metal_anomalous_sites(model)
    except PostMRPreparationError as exc:
        raise AutoRefineError(str(exc)) from exc
    if not sites:
        return report
    updated = json.loads(json.dumps(report))
    updated["postmr"]["anomalous"]["metal_sites"] = sites
    updated["postmr"]["anomalous"]["metal_sites_source"] = (
        "derived by AutoRefine from the PostMR prepared model (PostMR predates metal detection)"
    )
    return updated


MTZ_WAVELENGTH_METHOD = "MTZ header (phenix.mtz.dump)"
AUTOSOL_WAVELENGTH_METHOD = "autosol.wavelength"
_WAVELENGTH_AGREEMENT = 1e-4


def _usable_wavelength(value: object) -> float | None:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    value = float(value)
    return value if math.isfinite(value) and value > 0 else None


def _autosol_wavelength(report: Mapping[str, object]) -> float | None:
    autosol = report.get("autosol")
    return _usable_wavelength(autosol.get("wavelength")) if isinstance(autosol, Mapping) else None


def resolve_refinement_wavelength(
    report: Mapping[str, object],
    mtz_dump_output: str,
) -> tuple[float | None, dict[str, object]]:
    """Return the wavelength for scattering calculations and where it came from.

    The wavelength recorded in the observations' MTZ header is used whenever it
    is readable, so a metal-only structure with no AutoSol run still gets
    calculated f'/f''. The AutoSol record is a fallback for MTZ files without a
    usable header wavelength, and a cross-check otherwise.
    """
    from .reflection_data import ReflectionDataError, mtz_wavelength

    autosol = _autosol_wavelength(report)
    source: dict[str, object] = {
        "method": None,
        "mtz_dataset": None,
        "mtz_error": None,
        "autosol_wavelength": autosol,
        "warnings": [],
    }
    try:
        value, dataset = mtz_wavelength(mtz_dump_output)
    except ReflectionDataError as exc:
        source["mtz_error"] = str(exc)
        if autosol is None:
            return None, source
        source["method"] = AUTOSOL_WAVELENGTH_METHOD
        return autosol, source
    source["method"] = MTZ_WAVELENGTH_METHOD
    source["mtz_dataset"] = dataset
    if autosol is not None and abs(autosol - value) > _WAVELENGTH_AGREEMENT:
        source["warnings"].append(  # type: ignore[union-attr]
            f"AutoSol recorded wavelength {autosol:g} A but the MTZ header says "
            f"{value:g} A; the MTZ header value is used"
        )
    return value, source


def _missing_wavelength_message(source: Mapping[str, object] | None) -> str:
    detail = source.get("mtz_error") if isinstance(source, Mapping) else None
    message = (
        "No usable wavelength for the scattering calculation: the MTZ header has none"
        " and no AutoSol wavelength is recorded"
    )
    return f"{message} ({detail})" if detail else message


def build_reflection_plan(
    report: Mapping[str, object],
    observations: Path,
    mtz_dump_executable: Path,
    environment: Mapping[str, str] | None = None,
    phase_file: Path | None = None,
) -> ReflectionPlan:
    """Select observations without ever regenerating Free-R flags."""
    dump = _run_mtz_dump(observations, mtz_dump_executable, environment)
    free_r = _free_r_label(dump)
    candidates = _anomalous_candidates(report)
    anomalous_labels = _first_label_set(dump, (ANOMALOUS_F_LABELS,))
    mean_labels = _first_label_set(dump, MEAN_LABEL_SETS)
    if not candidates:
        if mean_labels is None:
            raise AutoRefineError("No supported mean observation labels were found")
        anomalous = False
        selected = mean_labels
        fallback = False
    elif anomalous_labels is not None:
        anomalous = True
        selected = anomalous_labels
        fallback = False
    else:
        if mean_labels is None:
            raise AutoRefineError(
                "PostMR found a heavy atom, but the STARANISO MTZ has neither a complete "
                "F(+)/F(-) quartet nor supported mean observations"
            )
        anomalous = False
        selected = mean_labels
        fallback = True

    phases: tuple[str, ...] = ()
    approved_autosol = False
    autosol = report.get("autosol")
    if isinstance(autosol, Mapping) and autosol.get("use_for_refinement") is True:
        approved_autosol = True
    if phase_file is not None:
        phase_dump = _run_mtz_dump(phase_file, mtz_dump_executable, environment)
        discovered = _first_label_set(phase_dump, HL_LABEL_SETS)
        if discovered is None:
            raise AutoRefineError(
                f"Approved phase file has no complete Hendrickson-Lattman quartet: {phase_file}"
            )
        phases = discovered
    wavelength, wavelength_source = resolve_refinement_wavelength(report, dump)
    return ReflectionPlan(
        observation_labels=selected,
        free_r_label=free_r,
        free_r_test_value=0,
        anomalous=anomalous,
        phase_labels=phases,
        phase_file=phase_file,
        anomalous_fallback=fallback,
        fallback_is_error=fallback and approved_autosol,
        resolution_limit=_resolution_limit(dump),
        wavelength=wavelength,
        wavelength_source=wavelength_source,
    )


def anomalous_selections(report: Mapping[str, object]) -> tuple[str, ...]:
    selections: list[str] = []
    for candidate in _anomalous_candidates(report):
        site = candidate.get("site")
        atom = candidate.get("atom_name")
        alternate = candidate.get("alternate")
        if not isinstance(site, str) or ":" not in site or not isinstance(atom, str):
            raise AutoRefineError("PostMR anomalous candidate is malformed")
        chain, residue = site.split(":", 1)
        if not chain or not residue or not atom:
            raise AutoRefineError("PostMR anomalous candidate has an empty selection field")
        selection = f"chain {chain} and resid {residue} and name {atom}"
        if isinstance(alternate, str) and alternate:
            selection += f" and altloc {alternate}"
        selections.append(selection)
    return tuple(selections)


#: A --fix-xyz atom that moved more than this (A) sends the round to review
#: (PDB coordinates have 0.001 A precision).
FIXED_XYZ_TOLERANCE = 0.002


@dataclass(frozen=True)
class _FixedResidue:
    """``--fix-xyz CHAIN:RESID`` for a residue with several atoms: all of them."""

    chain: str
    resid: str
    resname: str
    atoms: tuple[ModelAtom, ...]

    @property
    def label(self) -> str:
        return f"{self.resname} {self.chain}:{self.resid} (whole residue, {len(self.atoms)} atoms)"

    @property
    def selection(self) -> str:
        return f"chain {self.chain} and resid {self.resid}"

    @property
    def keys(self) -> set[tuple[str, str, str]]:
        return {(atom.chain, atom.resid, atom.name) for atom in self.atoms}


def _fixed_item(residues, ref: AtomRef) -> "ModelAtom | _FixedResidue":
    """One --fix-xyz item: the named atom, the only atom, or the whole residue."""
    atoms = residues.get((ref.chain, ref.resid))
    if ref.name is None and atoms and len({atom.name for _, atom in atoms}) > 1:
        if any(altloc.strip() for altloc, _ in atoms):
            raise CoordinationError(
                f"--fix-xyz atom {ref.label}: has alternate conformations; not supported yet"
            )
        return _FixedResidue(ref.chain, ref.resid, atoms[0][1].resname,
                             tuple(atom for _, atom in atoms))
    return find_atom(residues, ref, "--fix-xyz atom")


def _fixed_keys(item: "ModelAtom | _FixedResidue") -> set[tuple[str, str, str]]:
    if isinstance(item, _FixedResidue):
        return item.keys
    return {(item.chain, item.resid, item.name)}


def _fixed_record(item: "ModelAtom | _FixedResidue", final_atoms) -> dict[str, object]:
    """Start and final coordinates of a --fix-xyz item (a residue: its largest shift)."""
    if isinstance(item, _FixedResidue):
        final = {atom.name: atom for _, atom in final_atoms.get((item.chain, item.resid)) or []}
        shifts = [(math.dist(atom.xyz, final[atom.name].xyz), atom.name)
                  for atom in item.atoms if atom.name in final]
        complete = len(shifts) == len(item.atoms)
        shift, worst = max(shifts) if shifts and complete else (None, None)
        return {
            "atom": item.label,
            "selection": item.selection,
            "atoms": len(item.atoms),
            "start_xyz": None,
            "final_xyz": None,
            "shift": round(shift, 3) if shift is not None else None,   # largest of its atoms
            "largest_shift_atom": worst,
        }
    try:
        final_atom = find_atom(final_atoms, AtomRef(item.chain, item.resid, item.name))
    except CoordinationError:
        final_atom = None
    return {
        "atom": item.label,
        "selection": item.selection,
        "start_xyz": list(item.xyz),
        "final_xyz": list(final_atom.xyz) if final_atom is not None else None,
        "shift": round(math.dist(item.xyz, final_atom.xyz), 3) if final_atom is not None else None,
    }


def _individual_sites(fixed: Sequence[str]) -> str:
    """``refine.sites.individual``: every atom, less the --fix-xyz atoms."""
    if not fixed:
        return "all"
    if len(fixed) == 1:
        return f"all and not ({fixed[0]})"
    return "all and not (" + " or ".join(f"({selection})" for selection in fixed) + ")"


def write_recipe_parameters(
    path: Path,
    *,
    selector_policy: ReflectionSelectorPolicy,
    observations: Path,
    reflection_plan: ReflectionPlan,
    macro_cycles: int,
    processor_count: int,
    anomalous_atom_selections: Sequence[str],
    real_space_sites: bool = True,
    adp_mode: str = "group",
    refine_occupancies: bool = True,
    anomalous_mode: str = "refine",
    refine_coordinates: bool = True,
    xyz_wxc_scale: float = 0.5,
    anomalous_groups: Mapping[str, Mapping[str, object]] | None = None,
    fixed_site_selections: Sequence[str] = (),
) -> tuple[str, ...]:
    if macro_cycles < 1:
        raise AutoRefineError("AutoRefine requires at least one macrocycle")
    if adp_mode not in {"group", "individual", "none"}:
        raise AutoRefineError("ADP mode must be group, individual, or none")
    if anomalous_mode not in {"refine", "off", "fixed", "fdp-only"}:
        raise AutoRefineError("Anomalous mode must be refine, off, fixed, or fdp-only")
    if anomalous_mode in {"fixed", "fdp-only"}:
        if not reflection_plan.anomalous or not anomalous_atom_selections:
            raise AutoRefineError("Explicit scattering modes require anomalous observations and atom selections")
        if anomalous_groups is None or set(anomalous_groups) != set(anomalous_atom_selections):
            raise AutoRefineError("Explicit scattering values must match every anomalous selection")
        for group in anomalous_groups.values():
            if not isinstance(group, Mapping) or any(
                isinstance(group.get(key), bool)
                or not isinstance(group.get(key), (int, float))
                or not math.isfinite(group[key])
                for key in ("f_prime", "f_double_prime")
            ):
                raise AutoRefineError("Anomalous scattering values must be finite numbers")
            if group["f_double_prime"] < 0:
                raise AutoRefineError("Calculated f_double_prime must not be negative")
    elif anomalous_groups:
        raise AutoRefineError("Explicit scattering values require fixed or fdp-only mode")
    if real_space_sites and not refine_coordinates:
        raise AutoRefineError("Real-space coordinate refinement requires refine_coordinates")
    if fixed_site_selections and not refine_coordinates:
        raise AutoRefineError("--fix-xyz needs a recipe that refines coordinates")
    if (
        isinstance(xyz_wxc_scale, bool)
        or not isinstance(xyz_wxc_scale, (int, float))
        or not math.isfinite(xyz_wxc_scale)
        or xyz_wxc_scale <= 0
    ):
        raise AutoRefineError("X-ray/stereochemistry wxc_scale must be a positive finite number")
    strategies = ["individual_sites"] if refine_coordinates else []
    if real_space_sites:
        strategies.append("individual_sites_real_space")
    if adp_mode == "group":
        strategies.append("group_adp")
    elif adp_mode == "individual":
        strategies.append("individual_adp")
    if refine_occupancies:
        strategies.append("occupancies")
    if anomalous_atom_selections and anomalous_mode in {"refine", "fdp-only"}:
        strategies.append("group_anomalous")
    if not strategies:
        raise AutoRefineError("A refinement recipe must enable at least one strategy")

    observations = observations.expanduser().resolve()
    reflection_arrays: list[tuple[Path, list[str]]] = [
        (
            observations,
            [
                ",".join(reflection_plan.observation_labels),
                reflection_plan.free_r_label,
            ],
        )
    ]
    if reflection_plan.phase_labels:
        if reflection_plan.phase_file is None:
            raise AutoRefineError("Selected experimental phases have no reflection file")
        phase_file = reflection_plan.phase_file.expanduser().resolve()
        phase_labels = ",".join(reflection_plan.phase_labels)
        if phase_file == observations:
            reflection_arrays[0][1].append(phase_labels)
        else:
            reflection_arrays.append((phase_file, [phase_labels]))

    lines: list[str] = []
    if selector_policy.use_data_manager:
        lines.append("data_manager {")
        for reflection_file, label_sets in reflection_arrays:
            escaped_file = str(reflection_file).replace("\\", "\\\\").replace('"', '\\"')
            lines.extend([
                "  miller_array {",
                f'    file = "{escaped_file}"',
            ])
            for labels in label_sets:
                escaped_labels = labels.replace("\\", "\\\\").replace('"', '\\"')
                lines.extend([
                    "    labels {",
                    f'      name = "{escaped_labels}"',
                    "    }",
                ])
            lines.append("  }")
        lines.extend(["}", ""])
    lines.extend([
        "refinement {",
        "  main {",
        f"    number_of_macro_cycles = {macro_cycles}",
        '    target = "auto"',
        "    scattering_table = n_gaussian",
        f"    nproc = {processor_count}",
        "  }",
        "  refine {",
        "    strategy = " + " ".join(f"*{strategy}" for strategy in strategies),
        "    sites {",
        "      individual = " + _individual_sites(fixed_site_selections),
        "    }",
    ])
    if adp_mode == "group":
        lines.extend([
            "    adp {",
            "      group_adp_refinement_mode = one_adp_group_per_residue",
            "      group = all",
            "    }",
        ])
    elif adp_mode == "individual":
        lines.extend([
            "    adp {",
            "      individual {",
            "        isotropic = all",
            "      }",
            "    }",
        ])
    for selection in anomalous_atom_selections if anomalous_mode != "off" else ():
        escaped = selection.replace('"', '\\"')
        group = anomalous_groups[selection] if anomalous_groups else {}
        lines.extend([
            "    anomalous_scatterers {",
            "      group {",
            f'        selection = "{escaped}"',
            f"        f_prime = {group.get('f_prime', 0)}",
            f"        f_double_prime = {group.get('f_double_prime', 0)}",
            ("        refine = f_prime *f_double_prime" if anomalous_mode == "fdp-only"
             else "        refine = *f_prime *f_double_prime"),
            "      }",
            "    }",
        ])
    lines.extend([
        "  }",
        "  target_weights {",
        f"    optimize_xyz_weight = {refine_coordinates}",
        f"    optimize_adp_weight = {adp_mode != 'none'}",
        f"    wxc_scale = {xyz_wxc_scale:g}",
        "  }",
        "  output {",
        "    write_final_geo_file = True",
        "  }",
        "}",
        "",
    ])
    path.write_text("\n".join(lines), encoding="utf-8")
    return tuple(strategies)


def build_refine_command(
    executable: Path,
    model: Path,
    observations: Path,
    restraints: Sequence[Path],
    parameters: Path,
    plan: ReflectionPlan,
) -> list[str]:
    command = [
        str(executable.expanduser().resolve()),
        str(observations),
        str(model),
        *(str(path) for path in restraints),
    ]
    if plan.phase_file is not None:
        command.append(str(plan.phase_file))
    command.extend([
        str(parameters),
        "--overwrite",
        f"xray_data.file_name={observations}",
        'xray_data.labels=' + ",".join(plan.observation_labels),
        f"xray_data.r_free_flags.file_name={observations}",
        f"xray_data.r_free_flags.label={plan.free_r_label}",
        f"xray_data.r_free_flags.test_flag_value={plan.free_r_test_value}",
        "xray_data.r_free_flags.generate=False",
        'main.target="auto"',
        "ordered_solvent=False",
        "simulated_annealing=False",
        "output.prefix=refined",
        "output.write_model_cif_file=True",
        "output.write_reflection_cif_file=True",
        "output.export_final_f_model=True",
    ])
    if plan.phase_labels:
        command.append(f"experimental_phases.file_name={plan.phase_file}")
        command.append("experimental_phases.labels=" + ",".join(plan.phase_labels))
    if plan.anomalous:
        command.append("xray_data.force_anomalous_flag_to_be_equal_to=True")
    else:
        command.append("xray_data.force_anomalous_flag_to_be_equal_to=False")
    return command


_R_PAIR = re.compile(
    r"r[_ -]?work\s*[=:]\s*([0-9]*\.?[0-9]+).*?"
    r"r[_ -]?free\s*[=:]\s*([0-9]*\.?[0-9]+)",
    re.I,
)
_BONDS_ANGLES = re.compile(
    r"bonds?\s*[=:]\s*([0-9]*\.?[0-9]+).*?"
    r"angles?\s*[=:]\s*([0-9]*\.?[0-9]+)",
    re.I,
)
_CLASHSCORE = re.compile(r"clashscore\s*[=:]\s*([0-9]*\.?[0-9]+)", re.I)
_ANOMALOUS_GROUP = re.compile(
    r'Anomalous scatterer group:\s*Selection:\s*"([^"]+)".*?'
    r"f_prime:\s*([-+0-9.eE]+)\s*f_double_prime:\s*([-+0-9.eE]+)",
    re.I | re.S,
)


def _final_anomalous_values(log_text: str) -> dict[str, float]:
    values: dict[str, float] = {}
    for match in _ANOMALOUS_GROUP.finditer(log_text):
        values[match.group(1)] = float(match.group(3))
    return values


def calculated_anomalous_groups(
    report: Mapping[str, object],
    refine_executable: Path,
    environment: Mapping[str, str] | None,
    plan: ReflectionPlan | None = None,
) -> dict[str, dict[str, object]]:
    """Obtain explicit Henke values at the data wavelength.

    With a reflection plan, its wavelength (MTZ header first, AutoSol record as
    fallback) is used; without one, only the recorded AutoSol wavelength is
    available.
    """
    if plan is not None:
        wavelength = _usable_wavelength(plan.wavelength)
        wavelength_method = plan.wavelength_source.get("method")
        if wavelength is None:
            raise AutoRefineError(_missing_wavelength_message(plan.wavelength_source))
    else:
        wavelength = _autosol_wavelength(report)
        wavelength_method = AUTOSOL_WAVELENGTH_METHOD
        if wavelength is None:
            raise AutoRefineError(_missing_wavelength_message(None))
    selections = anomalous_selections(report)
    elements = {}
    for candidate, selection in zip(_anomalous_candidates(report), selections):
        site, atom, element = candidate.get("site"), candidate.get("atom_name"), candidate.get("element")
        if not isinstance(site, str) or ":" not in site or not isinstance(atom, str):
            continue
        if not isinstance(element, str) or re.fullmatch(r"[A-Za-z]{1,2}", element) is None:
            raise AutoRefineError(f"Unknown anomalous element at {site}")
        if selection in elements and elements[selection] != element.upper():
            raise AutoRefineError(f"Conflicting anomalous elements at {site}")
        elements[selection] = element.upper()
    if not selections or set(elements) != set(selections):
        raise AutoRefineError("Could not resolve every anomalous scattering selection")
    script = (
        "import json\nfrom cctbx.eltbx import henke\nvalues = {}\n"
        f"for element in {sorted(set(elements.values()))!r}:\n"
        f"    value = henke.table(element).at_angstrom({float(wavelength)!r})\n"
        "    values[element] = [value.fp(), value.fdp()]\n"
        "print('NASOLVE_SCATTERING_JSON:' + json.dumps(values))\n"
    )
    python = refine_executable.expanduser().resolve().parent / "phenix.python"
    try:
        completed = subprocess.run(
            [str(python), "-c", script],
            env=dict(environment) if environment is not None else None,
            text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
            check=False, timeout=30,
        )
        matches = re.findall(r"^NASOLVE_SCATTERING_JSON:(\{.*\})$", completed.stdout, re.M)
        if completed.returncode or len(matches) != 1:
            raise ValueError("Phenix returned no unique scattering result")
        values = json.loads(matches[0])
        result = {}
        for selection, element in elements.items():
            pair = values.get(element) if isinstance(values, dict) else None
            if not isinstance(pair, list) or len(pair) != 2 or any(
                isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v)
                for v in pair
            ) or pair[1] < 0:
                raise ValueError(f"Invalid calculated scattering values for {element}")
            result[selection] = {
                "f_prime": pair[0], "f_double_prime": pair[1], "element": element,
                "wavelength": wavelength, "source": "cctbx-henke",
                "wavelength_source": wavelength_method,
            }
        return result
    except (OSError, subprocess.TimeoutExpired, ValueError) as exc:
        raise AutoRefineError(f"Cannot calculate anomalous scattering: {exc}") from exc


def _henke_f_double_prime(
    refine_executable: Path,
    element: str,
    wavelength: float,
    environment: Mapping[str, str] | None,
) -> float | None:
    phenix_python = refine_executable.expanduser().resolve().parent / "phenix.python"
    if not phenix_python.is_file():
        return None
    script = (
        "from cctbx.eltbx import henke; "
        f"print(henke.table({element!r}).at_angstrom({wavelength!r}).fdp())"
    )
    try:
        completed = subprocess.run(
            [str(phenix_python), "-c", script],
            env=dict(environment) if environment is not None else None,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            check=False,
            timeout=30,
        )
    except (OSError, subprocess.TimeoutExpired):
        return None
    if completed.returncode:
        return None
    matches = re.findall(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?", completed.stdout)
    return float(matches[-1]) if matches else None


def anomalous_scatterer_diagnostics(
    log_text: str,
    model_path: Path | None,
    report: Mapping[str, object],
    refine_executable: Path,
    environment: Mapping[str, str] | None,
    resolution_limit: float | None,
    *,
    anomalous_mode: str = "refine",
    anomalous_groups: Mapping[str, Mapping[str, object]] | None = None,
    plan: ReflectionPlan | None = None,
) -> list[dict[str, object]]:
    """Compare refined anomalous strength with wavelength-calculated values."""
    if model_path is None or not model_path.is_file():
        return []
    if plan is not None:
        wavelength = _usable_wavelength(plan.wavelength)
        wavelength_method = plan.wavelength_source.get("method") if wavelength is not None else None
    else:
        wavelength = _autosol_wavelength(report)
        wavelength_method = AUTOSOL_WAVELENGTH_METHOD if wavelength is not None else None
    refined_values = _final_anomalous_values(log_text)
    final_primes = {match.group(1): float(match.group(2)) for match in _ANOMALOUS_GROUP.finditer(log_text)}
    lines = model_path.read_text(encoding="utf-8", errors="replace").splitlines()
    results: list[dict[str, object]] = []
    for candidate in _anomalous_candidates(report):
        site = candidate.get("site")
        atom_name = candidate.get("atom_name")
        element_value = candidate.get("element")
        if not isinstance(site, str) or ":" not in site or not isinstance(atom_name, str):
            continue
        chain, residue = site.split(":", 1)
        selection = f"chain {chain} and resid {residue} and name {atom_name}"
        alternate = candidate.get("alternate")
        if isinstance(alternate, str) and alternate:
            selection += f" and altloc {alternate}"
        record = next(
            (
                line for line in lines
                if (identity := _record_identity(line)) is not None
                and identity[0] == chain and identity[1] == residue
                and line[12:16].strip() == atom_name
                and (not alternate or line[16:17].strip() == alternate)
            ),
            None,
        )
        if record is None:
            continue
        try:
            occupancy = float(record[54:60])
            b_factor = float(record[60:66])
        except ValueError:
            continue
        element = (
            str(element_value).strip().upper()
            if isinstance(element_value, str) and element_value.strip()
            else record[76:78].strip().upper()
        )
        final_value = refined_values.get(selection)
        refined = final_value if anomalous_mode in {"refine", "fdp-only"} else None
        final_prime = final_primes.get(selection)
        calculated = (
            _henke_f_double_prime(refine_executable, element, wavelength, environment)
            if wavelength is not None and element else None
        )
        attenuation = (
            math.exp(-b_factor / (4.0 * resolution_limit * resolution_limit))
            if resolution_limit is not None and resolution_limit > 0 else None
        )
        results.append({
            "site": site,
            "atom_name": atom_name,
            "element": element,
            "wavelength": wavelength,
            "wavelength_source": wavelength_method,
            "resolution_limit": resolution_limit,
            "refined_f_double_prime": refined,
            "refined_f_prime": final_prime if anomalous_mode == "refine" else None,
            "final_f_double_prime": final_value,
            "final_f_prime": final_prime,
            "parameter_mode": anomalous_mode,
            "input_scattering": dict(anomalous_groups.get(selection, {})) if anomalous_groups else None,
            "calculated_f_double_prime": calculated,
            "model_occupancy": occupancy,
            "b_factor": b_factor,
            "calculated_f_double_prime_at_occupancy": (
                calculated * occupancy if calculated is not None else None
            ),
            "refined_f_double_prime_at_occupancy": (
                refined * occupancy if refined is not None else None
            ),
            "apparent_anomalous_occupancy": (
                refined * occupancy / calculated
                if refined is not None and calculated not in {None, 0.0} else None
            ),
            "b_attenuation_at_resolution_limit": attenuation,
            "calculated_contribution_at_resolution_limit": (
                calculated * occupancy * attenuation
                if calculated is not None and attenuation is not None else None
            ),
            "refined_contribution_at_resolution_limit": (
                refined * occupancy * attenuation
                if refined is not None and attenuation is not None else None
            ),
        })
    return results


def audit_terminal_phosphate_geometry(
    geometry_file: Path | None,
    sites: Sequence[str],
    *,
    sigma_threshold: float = _TERMINAL_GEOMETRY_REVIEW_SIGMA,
) -> dict[str, object]:
    """Audit declared 5'-terminal phosphates against Phenix's own final restraints.

    No ideal values are encoded here. The final .geo file supplies ideal, model,
    and sigma values. A future 3'-phosphate implementation can reuse the same
    normalized-deviation gate with its own restraint-block selector.
    """
    if (
        isinstance(sigma_threshold, bool)
        or not isinstance(sigma_threshold, (int, float))
        or not math.isfinite(sigma_threshold)
        or sigma_threshold <= 0
    ):
        raise AutoRefineError("Terminal-geometry sigma threshold must be positive and finite")

    requested = tuple(sites)
    if not requested:
        return {
            "status": "NOT_REQUESTED",
            "requires_review": False,
            "sigma_threshold": float(sigma_threshold),
            "sites": [],
        }

    if geometry_file is None or not geometry_file.is_file():
        return {
            "status": "REVIEW",
            "requires_review": True,
            "reason": "final-geometry-file-missing",
            "sigma_threshold": float(sigma_threshold),
            "sites": [
                {
                    "site": site,
                    "restraint_count": 0,
                    "expected_restraint_count": 11,
                    "max_sigma_deviation": None,
                    "severe_restraints": [],
                    "restraints": [],
                }
                for site in requested
            ],
        }

    lines = geometry_file.read_text(encoding="utf-8", errors="replace").splitlines()
    starts = [
        index
        for index, line in enumerate(lines)
        if line.startswith(("bond ", "angle "))
    ]

    aliases = {"O1P": "OP1", "O2P": "OP2", "O3P": "OP3"}
    terminal_oxygens = {"O5'", "OP1", "OP2", "OP3"}
    rows_by_site: dict[str, list[dict[str, object]]] = {
        site: [] for site in requested
    }

    for number, start in enumerate(starts):
        end = starts[number + 1] if number + 1 < len(starts) else len(lines)
        block = lines[start:end]
        text = "\n".join(block)
        kind = block[0].split(None, 1)[0]

        atoms: list[tuple[str, str, str]] = []
        for match in _GEO_ATOM.finditer(text):
            fields = match.group(1).split()
            if len(fields) < 4:
                continue
            name = aliases.get(fields[0], fields[0])
            atoms.append((name, fields[-2], fields[-1]))

        if kind == "bond" and len(atoms) != 2:
            continue
        if kind == "angle" and len(atoms) != 3:
            continue

        atom_names = tuple(atom[0] for atom in atoms)

        if kind == "bond":
            wanted = (
                "P" in atom_names
                and len(set(atom_names) & terminal_oxygens) == 1
            )
        else:
            wanted = (
                (
                    atom_names[1] == "P"
                    and atom_names[0] in terminal_oxygens
                    and atom_names[2] in terminal_oxygens
                    and atom_names[0] != atom_names[2]
                )
                or (
                    atom_names[1] == "O5'"
                    and {atom_names[0], atom_names[2]} == {"P", "C5'"}
                )
            )
        if not wanted:
            continue

        values = None
        for index, line in enumerate(block[:-1]):
            if all(label in line for label in ("ideal", "model", "delta", "sigma")):
                fields = block[index + 1].split()
                if len(fields) >= 4:
                    try:
                        values = tuple(float(value) for value in fields[:4])
                    except ValueError:
                        values = None
                break
        if values is None:
            continue

        ideal, model, delta, sigma = values
        sigma_deviation = (
            abs(delta) / sigma
            if sigma > 0 and math.isfinite(sigma)
            else math.inf
        )

        for site in requested:
            chain, resid = site.split(":", 1)
            if all(atom[1] == chain and atom[2] == resid for atom in atoms):
                rows_by_site[site].append({
                    "kind": kind,
                    "atoms": list(atom_names),
                    "ideal": ideal,
                    "model": model,
                    "delta": delta,
                    "sigma": sigma,
                    "sigma_deviation": sigma_deviation,
                    "severe": sigma_deviation >= sigma_threshold,
                })

    site_reports: list[dict[str, object]] = []
    requires_review = False

    for site in requested:
        restraints = rows_by_site[site]
        severe = [row for row in restraints if row["severe"] is True]
        complete = len(restraints) == 11
        maximum = max(
            (float(row["sigma_deviation"]) for row in restraints),
            default=None,
        )
        site_review = (not complete) or bool(severe)
        requires_review = requires_review or site_review
        site_reports.append({
            "site": site,
            "restraint_count": len(restraints),
            "expected_restraint_count": 11,
            "max_sigma_deviation": maximum,
            "severe_restraints": severe,
            "restraints": restraints,
            "requires_review": site_review,
        })

    return {
        "status": "REVIEW" if requires_review else "PASS",
        "requires_review": requires_review,
        "sigma_threshold": float(sigma_threshold),
        "geometry_file": str(geometry_file),
        "sites": site_reports,
    }


def write_terminal_phosphate_protection(
    audit: Mapping[str, object],
    destination: Path,
    *,
    sigma: float = 1.0,
    protect_sites: Sequence[str] | None = None,
    ideal_source: str = "source-checkpoint-final-phenix-geometry-audit",
) -> dict[str, object]:
    """Write local action=change restraints from Phenix's audited native ideals."""
    if (
        isinstance(sigma, bool)
        or not isinstance(sigma, (int, float))
        or not math.isfinite(sigma)
        or sigma <= 0
    ):
        raise AutoRefineError(
            "Terminal-geometry protection sigma must be positive and finite"
        )

    if not isinstance(ideal_source, str) or not ideal_source.strip():
        raise AutoRefineError(
            "Terminal-geometry protection ideal source must be a non-empty string"
        )
    ideal_source = ideal_source.strip()

    site_records = audit.get("sites")
    if not isinstance(site_records, list):
        raise AutoRefineError("Terminal-geometry audit has no site records")

    requested_sites: tuple[str, ...] | None = None
    if protect_sites is not None:
        requested_sites = tuple(protect_sites)
        if (
            not requested_sites
            or any(not isinstance(site, str) or ":" not in site for site in requested_sites)
            or len(set(requested_sites)) != len(requested_sites)
        ):
            raise AutoRefineError(
                "Explicit terminal-phosphate protection sites must be unique chain:resid values"
            )

    lines = ["refinement.geometry_restraints.edits {"]
    protected_sites: list[str] = []
    angle_count = 0
    allowed = {"P", "OP1", "OP2", "OP3", "O5'"}

    for item in site_records:
        if not isinstance(item, Mapping):
            continue

        site = item.get("site")
        if requested_sites is None:
            if item.get("requires_review") is not True:
                continue
        elif site not in requested_sites:
            continue
        restraints = item.get("restraints")
        if (
            not isinstance(site, str)
            or ":" not in site
            or not isinstance(restraints, list)
        ):
            raise AutoRefineError("Malformed terminal-geometry site record")

        chain, resid = site.split(":", 1)
        angles: list[tuple[tuple[str, str, str], float]] = []

        for row in restraints:
            if not isinstance(row, Mapping) or row.get("kind") != "angle":
                continue

            atoms = row.get("atoms")
            ideal = row.get("ideal")

            if (
                not isinstance(atoms, list)
                or len(atoms) != 3
                or not all(isinstance(atom, str) for atom in atoms)
            ):
                continue

            # Protect only the six P-centered internal phosphate angles.
            if atoms[1] != "P":
                continue

            atom_tuple = (atoms[0], atoms[1], atoms[2])
            if (
                any(atom not in allowed for atom in atom_tuple)
                or isinstance(ideal, bool)
                or not isinstance(ideal, (int, float))
                or not math.isfinite(ideal)
            ):
                raise AutoRefineError(
                    f"Malformed native terminal-phosphate angle at {site}"
                )

            angles.append((atom_tuple, float(ideal)))

        unique = {atoms for atoms, unused in angles}
        if len(angles) != 6 or len(unique) != 6:
            raise AutoRefineError(
                f"Terminal phosphate {site}: expected six native P-centered "
                f"angles, found {len(angles)}"
            )

        protected_sites.append(site)

        for atoms, ideal in angles:
            lines.extend([
                "  angle {",
                "    action = *change",
                f"    atom_selection_1 = chain {chain} and resid {resid} and name {atoms[0]}",
                f"    atom_selection_2 = chain {chain} and resid {resid} and name {atoms[1]}",
                f"    atom_selection_3 = chain {chain} and resid {resid} and name {atoms[2]}",
                f"    angle_ideal = {ideal:.6g}",
                f"    sigma = {float(sigma):.6g}",
                "  }",
            ])
            angle_count += 1

    if not protected_sites:
        raise AutoRefineError(
            "Terminal-geometry trigger contains no protectable phosphate site"
        )
    if requested_sites is not None and set(protected_sites) != set(requested_sites):
        missing = sorted(set(requested_sites) - set(protected_sites))
        raise AutoRefineError(
            "Terminal-phosphate protection audit is incomplete for: "
            + ", ".join(missing)
        )

    lines.extend(["}", ""])
    destination.write_text("\n".join(lines), encoding="utf-8")

    return {
        "schema_version": 1,
        "kind": "terminal-phosphate-protection",
        "path": str(destination),
        "sites": protected_sites,
        "angle_count": angle_count,
        "sigma": float(sigma),
        "ideal_source": ideal_source,
        "mechanism": "phenix-action-change",
    }


def _validate_terminal_geometry_protection(
    value: object,
    *,
    require_path: bool,
) -> dict[str, object] | None:
    """Validate semantic terminal-phosphate protection provenance."""
    if value is None:
        return None
    if not isinstance(value, Mapping):
        raise AutoRefineError("Terminal-geometry protection provenance is malformed")

    record = dict(value)
    if record.get("schema_version") != 1:
        raise AutoRefineError("Unsupported terminal-geometry protection schema")
    if record.get("kind") != "terminal-phosphate-protection":
        raise AutoRefineError("Terminal-geometry protection kind is malformed")

    sites = record.get("sites")
    if (
        not isinstance(sites, list)
        or not sites
        or any(not isinstance(site, str) or ":" not in site for site in sites)
        or len(set(sites)) != len(sites)
    ):
        raise AutoRefineError(
            "Terminal-geometry protection sites must be unique chain:resid values"
        )

    angle_count = record.get("angle_count")
    if (
        isinstance(angle_count, bool)
        or not isinstance(angle_count, int)
        or angle_count != 6 * len(sites)
    ):
        raise AutoRefineError(
            "Terminal-geometry protection must record six P-centered angles per site"
        )

    sigma = record.get("sigma")
    if (
        isinstance(sigma, bool)
        or not isinstance(sigma, (int, float))
        or not math.isfinite(sigma)
        or sigma <= 0
    ):
        raise AutoRefineError(
            "Terminal-geometry protection sigma must be positive and finite"
        )

    if record.get("mechanism") != "phenix-action-change":
        raise AutoRefineError("Terminal-geometry protection mechanism is malformed")

    ideal_source = record.get("ideal_source")
    if not isinstance(ideal_source, str) or not ideal_source.strip():
        raise AutoRefineError(
            "Terminal-geometry protection ideal source must be a non-empty string"
        )

    if require_path:
        path = record.get("path")
        if not isinstance(path, str) or not path:
            raise AutoRefineError(
                "Terminal-geometry protection has no restraint artifact path"
            )
    else:
        restraint = record.get("restraint")
        if not isinstance(restraint, Mapping):
            raise AutoRefineError(
                "Inherited terminal-geometry protection has no restraint artifact"
            )

    return record


def phenix_unused_files(log_text: str) -> list[str]:
    """The files phenix.refine lists under "Files not used by program:" (it
    could not read them, e.g. a PHIL file with a missing brace)."""
    lines = log_text.splitlines()
    unused: list[str] = []
    for index, line in enumerate(lines):
        if line.strip() != "Files not used by program:":
            continue
        position = index + 1
        if position < len(lines) and lines[position].strip() and set(lines[position].strip()) <= {"-"}:
            position += 1
        while position < len(lines) and lines[position].strip():
            if lines[position].strip() not in unused:
                unused.append(lines[position].strip())
            position += 1
    return unused


def parse_refinement_statistics(log_text: str, model_text: str = "") -> dict[str, object]:
    pairs = [(float(a), float(b)) for a, b in _R_PAIR.findall(log_text)]
    # Logs repeat some summaries; preserve changes while collapsing immediate duplicates.
    series: list[dict[str, float | int]] = []
    for work, free in pairs:
        if series and series[-1]["r_work"] == work and series[-1]["r_free"] == free:
            continue
        series.append({"index": len(series), "r_work": work, "r_free": free})
    geometry = [(float(a), float(b)) for a, b in _BONDS_ANGLES.findall(log_text)]
    clash_values = [float(value) for value in _CLASHSCORE.findall(log_text + "\n" + model_text)]
    final = series[-1] if series else None
    initial = series[0] if series else None
    final_geometry = geometry[-1] if geometry else (None, None)
    diagnostics: list[str] = []
    log_lines = log_text.splitlines()
    for index, line in enumerate(log_lines):
        stripped = line.strip()
        if re.match(r"^(?:WARNING\b|ERROR\b|Sorry\b|FATAL\b)", stripped, re.I):
            # "Sorry: Fatal problems interpreting model file:" names its cause
            # on the next, indented line: keep that line with it.
            following = log_lines[index + 1] if index + 1 < len(log_lines) else ""
            if (stripped.endswith(":") and len(stripped) > len(stripped.split(":")[0]) + 1
                    and following[:1].isspace() and following.strip()):
                stripped = f"{stripped} {following.strip()}"
            if stripped not in diagnostics:
                diagnostics.append(stripped)
    return {
        "initial_r_work": initial["r_work"] if initial else None,
        "initial_r_free": initial["r_free"] if initial else None,
        "r_work": final["r_work"] if final else None,
        "r_free": final["r_free"] if final else None,
        "r_free_minus_r_work": (
            round(float(final["r_free"]) - float(final["r_work"]), 6)
            if final else None
        ),
        "bond_rmsd": final_geometry[0],
        "angle_rmsd": final_geometry[1],
        "clashscore": clash_values[-1] if clash_values else None,
        "cycle_series": series,
        "diagnostics": diagnostics,
    }


def _write_metrics_tsv(path: Path, statistics: Mapping[str, object]) -> None:
    series = statistics.get("cycle_series")
    lines = ["index\tr_work\tr_free"]
    if isinstance(series, list):
        for item in series:
            if isinstance(item, Mapping):
                lines.append(f"{item.get('index')}\t{item.get('r_work')}\t{item.get('r_free')}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _is_coordination_drop(text: str) -> bool:
    """``--coordination METAL=drop``."""
    return "=" in text and text.split("=", 1)[1].strip().casefold() == "drop"


def _reference_path(reference: object, run: Path) -> Path | None:
    if not isinstance(reference, Mapping):
        return None
    path = resolve_artifact_path(reference, run)
    return path.resolve() if path is not None else None


def _coordination_drops(
    texts: Sequence[str], inherited: Sequence[object], run: Path, parent_id: str,
) -> dict[str, object]:
    """Which inherited coordination sites ``--coordination METAL=drop`` removes.

    Returns ``dropped`` (their records), ``files`` (their restraint files, which
    leave the restraint bundle), ``carried`` (other sites written in one of those
    files, to be written again) and ``kept`` (the rest, inherited as they are).
    """
    records = [item for item in inherited if isinstance(item, Mapping)]
    dropped: list[Mapping[str, object]] = []
    for text in texts:
        metal = parse_atom(text.split("=", 1)[0], "--coordination metal")
        matches = [
            item for item in records
            if isinstance(item.get("metal_key"), list) and len(item["metal_key"]) == 3
            and str(item["metal_key"][0]) == metal.chain and str(item["metal_key"][1]) == metal.resid
            and (metal.name is None or str(item["metal_key"][2]) == metal.name)
        ]
        if not matches:
            restrained = ", ".join(str(item.get("spec")) for item in records) or "none"
            raise CoordinationError(
                f"--coordination {text.strip()}: {metal.label} has no coordination restraints in "
                f"checkpoint {parent_id} (restrained there: {restrained})"
            )
        if len(matches) > 1:
            raise CoordinationError(
                f"--coordination {text.strip()}: more than one restrained metal in {metal.label}; "
                "give its atom name, e.g. B:101/AG"
            )
        if matches[0] in dropped:
            raise CoordinationError(f"--coordination {text.strip()}: {metal.label} is dropped twice")
        dropped.append(matches[0])
    files = {path for item in dropped
             if (path := _reference_path(item.get("restraint"), run)) is not None}
    carried = [item for item in records if item not in dropped
               and _reference_path(item.get("restraint"), run) in files]
    kept = [item for item in records if item not in dropped and item not in carried]
    return {"dropped": dropped, "files": files, "carried": carried, "kept": kept}


def _ligand_dictionaries(restraints: Sequence[object]) -> list[Path]:
    """The CIF ligand dictionaries among a round's restraint files (for Coot)."""
    found = []
    for path in restraints:
        if not isinstance(path, Path) or path.suffix.casefold() != ".cif":
            continue
        try:
            if not is_modification_only(path):
                found.append(path)
        except (OSError, UnicodeDecodeError):
            continue
    return found


def _discover_output(round_directory: Path, pattern: str) -> Path | None:
    candidates = sorted(
        (path.resolve() for path in round_directory.glob(pattern) if path.is_file()),
        key=lambda path: (path.stat().st_mtime_ns, path.name),
    )
    return candidates[-1] if candidates else None


def _discover_filtered_output(
    round_directory: Path,
    pattern: str,
    *,
    include: Callable[[Path], bool],
) -> Path | None:
    candidates = sorted(
        (
            path.resolve()
            for path in round_directory.glob(pattern)
            if path.is_file() and include(path)
        ),
        key=lambda path: (path.stat().st_mtime_ns, path.name),
    )
    return candidates[-1] if candidates else None


def _record_identity(line: str) -> tuple[str, str, str, str] | None:
    if line[0:6].strip().upper() not in {"ATOM", "HETATM"} or len(line) < 27:
        return None
    return (
        line[21:22].strip(),
        line[22:26].strip(),
        line[26:27].strip(),
        line[17:20].strip(),
    )


def validate_refined_model(path: Path, report: Mapping[str, object]) -> dict[str, object]:
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError as exc:
        raise AutoRefineError(f"Could not inspect refined model {path}: {exc}") from exc
    records = [line for line in lines if _record_identity(line) is not None]
    if not records:
        raise AutoRefineError("Refined model contains no coordinate records")
    postmr = report.get("postmr")
    actions = postmr.get("mutation_actions") if isinstance(postmr, Mapping) else None
    missing: list[str] = []
    if isinstance(actions, list):
        for action in actions:
            if not isinstance(action, Mapping):
                continue
            site, expected = action.get("site"), action.get("after")
            if not isinstance(site, str) or ":" not in site or not isinstance(expected, str):
                continue
            chain, residue = site.split(":", 1)
            if not any(
                (identity := _record_identity(line)) is not None
                and identity[0] == chain and identity[1] == residue and identity[3] == expected
                for line in records
            ):
                missing.append(f"{site} {expected}")
    for candidate in _anomalous_candidates(report):
        site, atom = candidate.get("site"), candidate.get("atom_name")
        if not isinstance(site, str) or ":" not in site or not isinstance(atom, str):
            continue
        chain, residue = site.split(":", 1)
        if not any(
            (identity := _record_identity(line)) is not None
            and identity[0] == chain and identity[1] == residue
            and line[12:16].strip() == atom
            for line in records
        ):
            missing.append(f"{site} atom {atom}")
    if missing:
        raise AutoRefineError(
            "Refined model is not checkpoint-compatible; missing " + ", ".join(missing)
        )
    try:
        phosphate_audit = validate_model_phosphate_policy(path, report)
    except PhosphateError as exc:
        raise AutoRefineError(f"Refined model phosphate validation failed: {exc}") from exc
    return {"validated": True, "coordinate_record_count": len(records), "required_items": missing,
            "phosphate_policy": phosphate_audit}


def _file_reference(path: Path, run: Path) -> dict[str, object]:
    return {
        **artifact_reference(path, run),
        "sha256": file_sha256(path),
        "size": path.stat().st_size,
    }


#: File types ``--restraints`` accepts: PHIL parameter files and CIF dictionaries.
_USER_RESTRAINT_SUFFIXES = frozenset({".eff", ".phil", ".params", ".cif"})


def _cached_file_referencer(
    run: Path,
) -> Callable[[Path], dict[str, object]]:
    """Build artifact references while hashing each resolved file only once."""
    cache: dict[Path, dict[str, object]] = {}

    def reference(path: Path) -> dict[str, object]:
        resolved = path.expanduser().resolve()
        if resolved not in cache:
            cache[resolved] = _file_reference(resolved, run)
        # Callers may annotate a reference; never expose the cached dictionary.
        return dict(cache[resolved])

    return reference


def _file_identity(path: Path) -> tuple[int, int, int, int, int]:
    status = path.stat()
    return (
        status.st_dev,
        status.st_ino,
        status.st_size,
        status.st_mtime_ns,
        status.st_ctime_ns,
    )


def _verify_phase_file(
    path: Path,
    expected_sha256: object,
    *,
    mismatch_message: str,
) -> _VerifiedPhase:
    try:
        identity_before = _file_identity(path)
        actual_sha256 = file_sha256(path)
        identity_after = _file_identity(path)
    except OSError as exc:
        raise AutoRefineError(f"Could not verify approved phase data {path}: {exc}") from exc
    if identity_before != identity_after:
        raise AutoRefineError(
            f"Approved phase data changed while it was being verified: {path}"
        )
    if (
        isinstance(expected_sha256, str)
        and actual_sha256 != expected_sha256.casefold()
    ):
        raise AutoRefineError(mismatch_message)
    return _VerifiedPhase(
        path=path,
        sha256=actual_sha256,
        size=identity_after[2],
        identity=identity_after,
    )


def _require_unchanged_phase(phase: _VerifiedPhase) -> None:
    try:
        identity = _file_identity(phase.path)
    except OSError as exc:
        raise AutoRefineError(
            f"Approved phase data disappeared while Phenix was running: {phase.path}"
        ) from exc
    if identity != phase.identity:
        raise AutoRefineError(
            f"Approved phase data changed while Phenix was running: {phase.path}"
        )


def _effective_phase(
    report: Mapping[str, object], inherited: Mapping[str, object], run: Path
) -> _VerifiedPhase | None:
    inherited_phase = inherited.get("phases")
    if isinstance(inherited_phase, Path) and inherited_phase.is_file():
        metadata = inherited.get("phase_metadata")
        expected = metadata.get("sha256") if isinstance(metadata, Mapping) else None
        return _verify_phase_file(
            inherited_phase,
            expected,
            mismatch_message=(
                f"Checkpoint phase data changed after it was frozen: {inherited_phase}"
            ),
        )
    autosol = report.get("autosol")
    outputs = autosol.get("outputs") if isinstance(autosol, Mapping) else None
    value = outputs.get("refinement_data") if isinstance(outputs, Mapping) else None
    if (
        isinstance(autosol, Mapping)
        and autosol.get("use_for_refinement") is True
    ):
        resolved = resolve_artifact_path(value, run)
        if resolved is None:
            raise AutoRefineError(
                "Approved AutoSol phase data is missing or failed checksum validation"
            )
        expected = outputs.get("refinement_data_sha256")
        embedded_expected = value.get("sha256") if isinstance(value, Mapping) else None
        if expected is None:
            expected = embedded_expected
        elif (
            isinstance(expected, str)
            and isinstance(embedded_expected, str)
            and expected.casefold() != embedded_expected.casefold()
        ):
            raise AutoRefineError("Approved AutoSol phase checksums disagree")
        if expected is not None and (
            not isinstance(expected, str)
            or re.fullmatch(r"[0-9a-fA-F]{64}", expected) is None
        ):
            raise AutoRefineError("Approved AutoSol phase checksum is malformed")
        return _verify_phase_file(
            resolved,
            expected,
            mismatch_message=(
                "Approved AutoSol phase data failed checksum validation"
            ),
        )
    return None


def _prepare_terminal_phosphate_protection(
    model: Path,
    restraints: Sequence[Path],
    refine_executable: Path,
    environment: Mapping[str, str] | None,
    sites: Sequence[str],
) -> dict[str, object]:
    """Harvest Phenix terminal-phosphate ideals before creating a refine round."""
    requested = tuple(sites)
    if not requested:
        raise AutoRefineError(
            "Pre-refinement terminal protection requires at least one declared site"
        )

    refine_path = Path(refine_executable).expanduser()
    candidates = [
        refine_path.parent / "phenix.pdb_interpretation",
        refine_path.resolve().parent / "phenix.pdb_interpretation",
    ]
    interpreter = next(
        (candidate for candidate in dict.fromkeys(candidates) if candidate.is_file()),
        None,
    )
    if interpreter is None:
        raise AutoRefineError(
            "Declared terminal phosphate requires proactive protection, but "
            "phenix.pdb_interpretation was not found beside phenix.refine"
        )

    with tempfile.TemporaryDirectory(
        prefix="nasolve-terminal-geometry-"
    ) as directory:
        work = Path(directory)
        command = [
            str(interpreter),
            str(model),
            *(str(path) for path in restraints),
            "write_geo=True",
        ]
        try:
            completed = subprocess.run(
                command,
                cwd=work,
                env=dict(environment) if environment is not None else None,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                check=False,
            )
        except OSError as exc:
            raise AutoRefineError(
                f"Could not launch phenix.pdb_interpretation for terminal "
                f"protection: {exc}"
            ) from exc

        log_text = completed.stdout
        if completed.returncode:
            tail = "\n".join(log_text.splitlines()[-10:])
            detail = f"\n{tail}" if tail else ""
            raise AutoRefineError(
                "phenix.pdb_interpretation failed while preparing proactive "
                f"terminal-phosphate protection with status "
                f"{completed.returncode}{detail}"
            )

        geometry_files = sorted(
            path.resolve() for path in work.glob("*.geo") if path.is_file()
        )
        if len(geometry_files) != 1:
            raise AutoRefineError(
                "phenix.pdb_interpretation did not produce exactly one .geo "
                f"file for proactive terminal-phosphate protection; found "
                f"{len(geometry_files)}"
            )

        geometry_file = geometry_files[0]
        audit = audit_terminal_phosphate_geometry(
            geometry_file,
            requested,
        )
        site_records = audit.get("sites")
        if not isinstance(site_records, list):
            raise AutoRefineError(
                "Pre-refinement terminal-geometry audit has no site records"
            )
        incomplete = [
            str(item.get("site"))
            for item in site_records
            if not isinstance(item, Mapping)
            or item.get("restraint_count") != 11
        ]
        if incomplete:
            raise AutoRefineError(
                "Phenix pre-refinement geometry is incomplete for declared "
                "terminal phosphate site(s): " + ", ".join(incomplete)
            )

        protection_file = work / "terminal_phosphate_protection.phil"
        record = write_terminal_phosphate_protection(
            audit,
            protection_file,
            protect_sites=requested,
            ideal_source=(
                "pre-refinement-phenix.pdb_interpretation-geometry"
            ),
        )

        return {
            "geometry_text": geometry_file.read_text(
                encoding="utf-8", errors="replace"
            ),
            "log_text": log_text,
            "protection_text": protection_file.read_text(encoding="utf-8"),
            "record": {
                key: value for key, value in record.items() if key != "path"
            },
        }


def _update_run_report(run: Path, round_payload: Mapping[str, object]) -> None:
    report = _run_report(run)
    history = report.setdefault("autorefine_history", [])
    if not isinstance(history, list):
        raise AutoRefineError("Run report has malformed AutoRefine history")
    history.append(dict(round_payload))
    report["stage"] = "autorefine"
    report["status"] = round_payload["status"]
    report["message"] = round_payload["message"]
    report["updated_utc"] = round_payload["created_utc"]
    report["autorefine"] = dict(round_payload)
    _write_json(run / "report.json", report)


def execute_autorefine(
    run_directory: Path,
    refine_executable: Path,
    mtz_dump_executable: Path,
    *,
    phenix_version: str,
    environment: Mapping[str, str] | None = None,
    from_checkpoint: str | None = None,
    recipe: str = "AutoRefine/default",
    macro_cycles: int = 5,
    processor_count: int | None = None,
    use_experimental_phases: bool = True,
    real_space_sites: bool = True,
    adp_mode: str = "group",
    refine_occupancies: bool = True,
    anomalous_mode: str = "refine",
    refine_coordinates: bool = True,
    anomalous_groups: Mapping[str, Mapping[str, object]] | None = None,
    extra_restraints: Sequence[Path] = (),
    user_restraints: Sequence[Path] = (),
    coordination: Sequence[str] = (),
    coordination_geometry: Sequence[str] = (),
    start_model: Path | None = None,
    fix_xyz: Sequence[str] = (),
    terminal_geometry_protection: Mapping[str, object] | None = None,
    auto_select_success: bool = True,
    progress: Callable[[str, Path], None] | None = None,
    live_report: Callable[[str], None] | None = None,
    name: str | None = None,
) -> AutoRefineResult:
    """Run one quiet refinement round and append an immutable checkpoint.

    ``user_restraints`` (``nasolve autorefine --restraints FILE``) are copied
    into ``round_NNN/extra_restraints/``; phenix.refine gets the copies, the
    checkpoint records them (run-anchored, checksummed), and later rounds from
    that checkpoint keep them. A file whose contents are already in the parent
    checkpoint's restraints is refused, so nothing is applied twice.

    ``coordination`` (``--coordination METAL=DONOR,...``) restrains metal
    sites to their donors (``metal_coordination``: bonds from the lab table,
    a 0-degree donor-donor-metal angle for two donors), written to
    ``round_NNN/metal_coordination.eff``, passed to phenix.refine and kept by
    later rounds like ``--restraints``. The checkpoint records the sites
    (``metal_coordination``); a metal the parent checkpoint already restrains
    is refused, since Phenix stops on a bond added twice.
    ``coordination_geometry`` (``--geometry [METAL=]PRESET``) gives a site a
    preset geometry, e.g. ``sqp``: square planar, 90-degree angles between
    donors listed next to each other.

    ``start_model`` (``--model FILE``) starts the round from that PDB instead
    of the parent checkpoint's model; data, phases and restraints still come
    from the parent, which stays the round's parent. It is checked like the
    parent's model before anything is created, then copied to
    ``round_NNN/start_model.pdb`` (what phenix.refine gets) and recorded
    (``inputs.start_model``, checkpoint ``start_model``) with its checksum.

    ``fix_xyz`` (``--fix-xyz CHAIN:RESID[/ATOM]``) leaves those atoms out of
    coordinate refinement (``refine.sites.individual = all and not (...)``)
    for this round only; occupancy, B and anomalous terms are still refined.
    Their start and final coordinates are recorded (``fixed_xyz``); one that
    moved more than ``FIXED_XYZ_TOLERANCE`` sends the round to review.
    """
    xyz_wxc_scale = (
        0.1
        if recipe == "AutoRefine/geometry-conservative"
        else 0.5
    )
    selector_policy = reflection_selector_policy(phenix_version)
    try:
        run, registry = initialize_registry(run_directory)
        parent = resolve_checkpoint(registry, from_checkpoint)
        if parent.get("usable") is not True:
            raise AutoRefineError(f"Checkpoint {parent.get('id')} is not reusable")
        # --name: checked before anything is made; the new checkpoint gets it.
        bookmark = check_new_bookmark(registry, name) if name is not None else None
        inherited = (
            _inherited_paths_for_autorefine(parent, run)
            if use_experimental_phases
            else inherited_paths(parent, run)
        )
    except CheckpointError as exc:
        raise AutoRefineError(str(exc)) from exc
    report = with_postmr_metal_sites(_run_report(run), run)
    try:
        terminal_phosphate_sites = requested_op3_sites(report)
    except PhosphateError as exc:
        raise AutoRefineError(f"Malformed frozen terminal-phosphate intent: {exc}") from exc
    verified_phase = (
        _effective_phase(report, inherited, run)
        if use_experimental_phases
        else None
    )
    phase_file = verified_phase.path if verified_phase is not None else None
    observations = inherited["observations"]
    model = inherited["model"]
    restraints = inherited["restraints"]
    assert isinstance(observations, Path) and isinstance(model, Path)
    assert isinstance(restraints, list)

    parent_restraint_records = parent.get("restraints", [])
    if not isinstance(parent_restraint_records, list):
        raise AutoRefineError("Parent checkpoint restraint provenance is malformed")

    inherited_terminal_protection = _validate_terminal_geometry_protection(
        parent.get("terminal_geometry_protection"),
        require_path=False,
    )
    requested_terminal_protection = _validate_terminal_geometry_protection(
        terminal_geometry_protection,
        require_path=True,
    )
    if inherited_terminal_protection is not None:
        inherited_ref = inherited_terminal_protection.get("restraint")
        if inherited_ref not in parent_restraint_records:
            raise AutoRefineError(
                "Inherited terminal-geometry protection restraint is not present "
                "in the parent checkpoint restraint bundle"
            )
    if (
        inherited_terminal_protection is not None
        and requested_terminal_protection is not None
    ):
        raise AutoRefineError(
            "Parent checkpoint already carries terminal-geometry protection; "
            "refusing to stack another protection record"
        )

    seen_restraints = {
        path.expanduser().resolve()
        for path in restraints
        if isinstance(path, Path)
    }
    resolved_extra_restraints: list[Path] = []
    for value in extra_restraints:
        path = Path(value).expanduser().resolve()
        if not path.is_file():
            raise AutoRefineError(
                f"Additional refinement restraint does not exist: {path}"
            )
        if path in seen_restraints:
            continue
        seen_restraints.add(path)
        resolved_extra_restraints.append(path)

    restraints = [*restraints, *resolved_extra_restraints]

    in_use = {file_sha256(path) for path in restraints if isinstance(path, Path) and path.is_file()}
    user_sources: list[tuple[Path, str]] = []
    for value in user_restraints:
        source = Path(value).expanduser().resolve()
        if not source.is_file():
            raise AutoRefineError(f"Restraint file does not exist: {source}")
        if source.suffix.lower() not in _USER_RESTRAINT_SUFFIXES:
            raise AutoRefineError(
                f"--restraints takes PHIL (.eff, .phil, .params) or CIF (.cif) restraint "
                f"files, not {source.name}"
            )
        if source.suffix.lower() != ".cif":
            try:
                scan_phil(source.read_text(encoding="utf-8", errors="replace"))
            except PhilSyntaxError as exc:
                raise AutoRefineError(
                    f"--restraints {source.name} is not valid PHIL ({exc}); "
                    "phenix.refine would not load it"
                ) from exc
        digest = file_sha256(source)
        if digest in in_use:
            raise AutoRefineError(
                f"{source.name} is already in the restraints of checkpoint {parent.get('id')} "
                "(or given twice); it would be applied twice"
            )
        in_use.add(digest)
        user_sources.append((source, digest))

    requested_terminal_protection_path: Path | None = None
    if requested_terminal_protection is not None:
        requested_terminal_protection_path = Path(
            str(requested_terminal_protection["path"])
        ).expanduser().resolve()
        protection_reference = artifact_reference(
            requested_terminal_protection_path,
            run,
        )
        if protection_reference.get("anchor") == "absolute":
            raise AutoRefineError(
                "Terminal-geometry protection artifact must be stored inside "
                "the NASolve run for portable checkpoint provenance"
            )
        if requested_terminal_protection_path not in resolved_extra_restraints:
            raise AutoRefineError(
                "Terminal-geometry protection artifact must be supplied as a new "
                "extra refinement restraint"
            )

    start_source: Path | None = None
    start_digest: str | None = None
    parent_model = model
    if start_model is not None:
        start_source = Path(start_model).expanduser().resolve()
        if not start_source.is_file():
            raise AutoRefineError(f"Starting model does not exist: {start_source}")
        if start_source.suffix.lower() != ".pdb":
            raise AutoRefineError(f"--model takes a PDB file (.pdb), not {start_source.name}")
        start_digest = file_sha256(start_source)
        model = start_source
    validate_refined_model(model, report)
    fixed_atoms = []
    if fix_xyz:
        try:
            start_atoms = read_model_atoms(model)
            for text in fix_xyz:
                atom = _fixed_item(start_atoms, parse_atom(text, "--fix-xyz atom"))
                for item in fixed_atoms:
                    if _fixed_keys(item) & _fixed_keys(atom):
                        raise CoordinationError(
                            f"--fix-xyz: {atom.label} is given twice" if item.label == atom.label
                            else f"--fix-xyz: {atom.label} overlaps {item.label}")
                fixed_atoms.append(atom)
        except CoordinationError as exc:
            raise AutoRefineError(str(exc)) from exc
        if not refine_coordinates:
            raise AutoRefineError("--fix-xyz needs a recipe that refines coordinates")
    parent_coordination = parent.get("metal_coordination") or []
    if not isinstance(parent_coordination, list):
        raise AutoRefineError("Parent checkpoint metal-coordination record is malformed")
    # --coordination METAL=drop (user, 2026-11-26): inherited coordination removed.
    drop_texts = [text for text in coordination if _is_coordination_drop(text)]
    add_texts = [text for text in coordination if not _is_coordination_drop(text)]
    try:
        coordination_drops = _coordination_drops(drop_texts, parent_coordination, run,
                                                 str(parent.get("id")))
    except CoordinationError as exc:
        raise AutoRefineError(str(exc)) from exc
    kept_coordination = coordination_drops["kept"]
    if coordination_drops["files"]:
        # The dropped metals' restraint files leave the bundle; metals that shared
        # a file with them are written again into this round's file.
        removed = coordination_drops["files"]
        restraints = [path for path in restraints
                      if not (isinstance(path, Path) and path.resolve() in removed)]
        parent_restraint_records = [
            record for record in parent_restraint_records
            if _reference_path(record, run) not in removed
        ]
    coordination_sites = []
    carried_sites = []
    if coordination_geometry and not add_texts:
        raise AutoRefineError("--geometry needs --coordination (the metal and its donors)")
    try:
        if add_texts:
            coordination_sites = plan_coordination(
                model, [parse_coordination(text) for text in add_texts],
                [parse_geometry(text) for text in coordination_geometry])
        carried = coordination_drops["carried"]
        if carried:
            carried_sites = plan_coordination(
                model, [parse_coordination(str(item.get("spec"))) for item in carried],
                [parse_geometry("{}:{}/{}={}".format(*item["metal_key"], item["preset"]))
                 for item in carried if item.get("preset")])
    except CoordinationError as exc:
        raise AutoRefineError(str(exc)) from exc
    if coordination_sites:
        restrained = {tuple(item.get("metal_key") or ()): item
                      for item in [*kept_coordination, *coordination_drops["carried"]]
                      if isinstance(item, Mapping)}
        for site in coordination_sites:
            key = (site.metal.chain, site.metal.resid, site.metal.name)
            if key in restrained:
                raise AutoRefineError(
                    f"{site.metal.label} already has coordination restraints from checkpoint "
                    f"{parent.get('id')} ({restrained[key].get('spec')}); drop them in the same "
                    f"command with --coordination {site.metal.chain}:{site.metal.resid}=drop, "
                    "or start from an earlier checkpoint (--from)"
                )
    plan = build_reflection_plan(
        report,
        observations,
        mtz_dump_executable,
        environment,
        phase_file,
    )
    selections = anomalous_selections(report) if plan.anomalous else ()

    automatic_terminal_seed: dict[str, object] | None = None
    if (
        terminal_phosphate_sites
        and inherited_terminal_protection is None
        and requested_terminal_protection is None
    ):
        automatic_terminal_seed = _prepare_terminal_phosphate_protection(
            model,
            [*restraints, *(source for source, _ in user_sources)],
            refine_executable,
            environment,
            terminal_phosphate_sites,
        )

    checkpoint_id = next_checkpoint_id(registry, "refine")
    round_number = int(checkpoint_id.rsplit("-", 1)[1])
    round_directory = run / "AutoRefine" / f"round_{round_number:03d}"
    try:
        round_directory.mkdir(parents=True)
    except FileExistsError as exc:
        raise AutoRefineError(
            f"Refinement round already exists; refusing to overwrite {round_directory}"
        ) from exc

    start_model_record: dict[str, object] | None = None
    if start_source is not None:
        copy = round_directory / "start_model.pdb"
        shutil.copyfile(start_source, copy)
        if file_sha256(copy) != start_digest:
            raise AutoRefineError(f"{start_source} changed while it was being copied")
        model = copy.resolve()
        start_model_record = {"source": str(start_source), "sha256": start_digest,
                              "copy": str(model), "instead_of": str(parent_model)}

    user_restraint_records: list[dict[str, object]] = []
    if user_sources:
        copies = round_directory / "extra_restraints"
        copies.mkdir()
        for index, (source, digest) in enumerate(user_sources, 1):
            copy = copies / source.name
            if copy.exists():   # two files with the same name
                copy = copies / f"{index:02d}_{source.name}"
            shutil.copyfile(source, copy)
            if file_sha256(copy) != digest:
                raise AutoRefineError(f"{source} changed while it was being copied")
            resolved_extra_restraints.append(copy)
            restraints.append(copy)
            user_restraint_records.append(
                {"source": str(source), "sha256": digest, "copy": str(copy)}
            )

    coordination_path: Path | None = None
    coordination_records = [coordination_record(site) for site in coordination_sites]
    carried_records = [
        {**coordination_record(site), "carried_over_from": item.get("restraint")}
        for site, item in zip(carried_sites, coordination_drops["carried"])
    ]
    if coordination_sites or carried_sites:
        coordination_path = round_directory / "metal_coordination.eff"
        coordination_path.write_text(coordination_phil([*coordination_sites, *carried_sites]),
                                     encoding="utf-8")
        resolved_extra_restraints.append(coordination_path)
        restraints.append(coordination_path)

    pre_refinement_geometry: Path | None = None
    pre_refinement_geometry_log: Path | None = None
    if automatic_terminal_seed is not None:
        geometry_text = automatic_terminal_seed.get("geometry_text")
        geometry_log_text = automatic_terminal_seed.get("log_text")
        protection_text = automatic_terminal_seed.get("protection_text")
        seed_record = automatic_terminal_seed.get("record")
        if (
            not isinstance(geometry_text, str)
            or not isinstance(geometry_log_text, str)
            or not isinstance(protection_text, str)
            or not isinstance(seed_record, Mapping)
        ):
            raise AutoRefineError(
                "Internal proactive terminal-protection preparation record "
                "is malformed"
            )

        pre_refinement_geometry = (
            round_directory / "terminal_geometry_pre_refine.geo"
        )
        pre_refinement_geometry_log = (
            round_directory / "terminal_geometry_pre_refine.log"
        )
        protection_path = (
            round_directory / "terminal_phosphate_protection.phil"
        )
        pre_refinement_geometry.write_text(
            geometry_text,
            encoding="utf-8",
        )
        pre_refinement_geometry_log.write_text(
            geometry_log_text,
            encoding="utf-8",
        )
        protection_path.write_text(
            protection_text,
            encoding="utf-8",
        )

        requested_terminal_protection = (
            _validate_terminal_geometry_protection(
                {
                    **dict(seed_record),
                    "path": str(protection_path),
                },
                require_path=True,
            )
        )
        if requested_terminal_protection is None:
            raise AutoRefineError(
                "Automatic terminal protection unexpectedly produced no record"
            )
        requested_terminal_protection_path = protection_path
        resolved_extra_restraints.append(protection_path)
        restraints.append(protection_path)

    parameters = round_directory / "autorefine.params"
    nproc = max(1, processor_count if processor_count is not None else (os.cpu_count() or 1))
    strategies = write_recipe_parameters(
        parameters,
        selector_policy=selector_policy,
        observations=observations,
        reflection_plan=plan,
        macro_cycles=macro_cycles,
        processor_count=nproc,
        anomalous_atom_selections=selections,
        real_space_sites=real_space_sites,
        adp_mode=adp_mode,
        refine_occupancies=refine_occupancies,
        anomalous_mode=anomalous_mode,
        refine_coordinates=refine_coordinates,
        xyz_wxc_scale=xyz_wxc_scale,
        anomalous_groups=anomalous_groups,
        fixed_site_selections=[atom.selection for atom in fixed_atoms],
    )
    command = build_refine_command(
        refine_executable,
        model,
        observations,
        restraints,
        parameters,
        plan,
    )
    log_path = round_directory / "phenix.refine.log"
    preflight_log = round_directory / "phenix.refine.preflight.log"
    preflight_command = [command[0], "--dry_run", *command[1:]]
    if progress is not None:
        progress(checkpoint_id, log_path)
    preflight_failed = False
    live_record: dict[str, object] | None = None   # phenix.refine never ran
    try:
        with preflight_log.open("w", encoding="utf-8") as preflight_handle:
            preflight = subprocess.run(
                preflight_command,
                cwd=round_directory,
                env=dict(environment) if environment is not None else None,
                text=True,
                stdout=preflight_handle,
                stderr=subprocess.STDOUT,
                check=False,
            )
    except OSError as exc:
        preflight_log.write_text(
            f"NASolve could not launch phenix.refine preflight: {exc}\n", encoding="utf-8"
        )
        log_path.write_text(
            f"Refinement preflight failed; see {preflight_log}\n", encoding="utf-8"
        )
        completed_returncode = 127
        preflight_failed = True
    else:
        if preflight.returncode:
            log_path.write_text(
                f"Refinement preflight failed with status {preflight.returncode}; "
                f"see {preflight_log}\n",
                encoding="utf-8",
            )
            completed_returncode = preflight.returncode
            preflight_failed = True
        else:
            # Snapshots after each macro-cycle for "nasolve show RUN --live".
            live = LiveSnapshots(
                round_directory,
                refine_executable.expanduser().resolve().parent / "phenix.python",
                environment,
                checkpoint_id=checkpoint_id,
                parent_checkpoint=str(parent.get("id")),
                start_model=model,
                dictionaries=_ligand_dictionaries(restraints),
                macro_cycles=macro_cycles,
                report=live_report,
            )
            try:
                with log_path.open("w", encoding="utf-8") as log_handle:
                    completed_returncode = run_with_snapshots(
                        command,
                        cwd=round_directory,
                        environment=environment,
                        log_handle=log_handle,
                        watcher=live,
                    )
            except OSError as exc:
                log_path.write_text(
                    f"NASolve could not launch phenix.refine: {exc}\n", encoding="utf-8"
                )
                completed_returncode = 127
            live_record = live.record()
    log_text = log_path.read_text(encoding="utf-8", errors="replace")
    output_model = _discover_output(round_directory, "refined_*.pdb")
    model_cif = _discover_filtered_output(
        round_directory,
        "refined_*.cif",
        include=lambda path: "reflection" not in path.name.casefold(),
    )
    reflection_cif = _discover_filtered_output(
        round_directory,
        "refined_*.cif",
        include=lambda path: "reflection" in path.name.casefold(),
    )
    map_coefficients = _discover_output(round_directory, "refined_*map_coeffs.mtz")
    if map_coefficients is None and output_model is not None:
        legacy_map = output_model.with_suffix(".mtz")
        if legacy_map.is_file():
            map_coefficients = legacy_map.resolve()
    output_reflections = _discover_filtered_output(
        round_directory,
        "refined_*.mtz",
        include=lambda path: "map_coeffs" not in path.name.casefold(),
    )
    final_geometry = _discover_output(round_directory, "refined_*_final.geo")
    terminal_geometry_audit = audit_terminal_phosphate_geometry(
        final_geometry,
        terminal_phosphate_sites,
    )
    model_text = (
        output_model.read_text(encoding="utf-8", errors="replace")
        if output_model is not None else ""
    )
    statistics = parse_refinement_statistics(log_text, model_text)
    unused_files = phenix_unused_files(log_text)
    statistics["terminal_geometry_audit"] = terminal_geometry_audit
    statistics["anomalous_scatterers"] = anomalous_scatterer_diagnostics(
        log_text,
        output_model,
        report,
        refine_executable,
        environment,
        plan.resolution_limit,
        anomalous_mode=anomalous_mode,
        anomalous_groups=anomalous_groups,
        plan=plan,
    ) if plan.anomalous else []
    _write_metrics_tsv(round_directory / "metrics.tsv", statistics)
    compatibility: dict[str, object] = {"validated": False}
    compatibility_error: str | None = None
    if output_model is not None:
        try:
            compatibility = validate_refined_model(output_model, report)
        except AutoRefineError as exc:
            compatibility_error = str(exc)

    # --fix-xyz: did the fixed atoms stay where they were?
    fixed_records: list[dict[str, object]] = []
    if fixed_atoms:
        final_atoms = read_model_atoms(output_model) if output_model is not None else {}
        for atom in fixed_atoms:
            fixed_records.append(_fixed_record(atom, final_atoms))
    moved_fixed = [record for record in fixed_records
                   if record["shift"] is not None and record["shift"] > FIXED_XYZ_TOLERANCE]

    file_reference = _cached_file_referencer(run)
    model_reference = file_reference(output_model) if output_model is not None else None
    extra_restraint_references = [
        file_reference(path) for path in resolved_extra_restraints
    ]

    terminal_protection_record: dict[str, object] | None
    if requested_terminal_protection is not None:
        assert requested_terminal_protection_path is not None
        terminal_protection_record = {
            key: value
            for key, value in requested_terminal_protection.items()
            if key != "path"
        }
        terminal_protection_record["restraint"] = file_reference(
            requested_terminal_protection_path
        )
        if pre_refinement_geometry is not None:
            terminal_protection_record["source_geometry"] = file_reference(
                pre_refinement_geometry
            )
        if pre_refinement_geometry_log is not None:
            terminal_protection_record["source_log"] = file_reference(
                pre_refinement_geometry_log
            )
    elif inherited_terminal_protection is not None:
        terminal_protection_record = dict(inherited_terminal_protection)
    else:
        terminal_protection_record = None

    output_references = {
        "model_cif": file_reference(model_cif) if model_cif else None,
        "reflection_cif": file_reference(reflection_cif) if reflection_cif else None,
        "map_coefficients": (
            file_reference(map_coefficients) if map_coefficients else None
        ),
        "refinement_reflections": (
            file_reference(output_reflections) if output_reflections else None
        ),
        "final_geometry": (
            file_reference(final_geometry) if final_geometry else None
        ),
        "terminal_geometry_pre_refine": (
            file_reference(pre_refinement_geometry)
            if pre_refinement_geometry is not None
            else None
        ),
        "terminal_geometry_pre_refine_log": (
            file_reference(pre_refinement_geometry_log)
            if pre_refinement_geometry_log is not None
            else None
        ),
        "metrics_tsv": file_reference(round_directory / "metrics.tsv"),
        "full_log": file_reference(log_path),
        "preflight_log": file_reference(preflight_log),
    }

    phase_error: str | None = None
    if verified_phase is not None:
        try:
            _require_unchanged_phase(verified_phase)
        except AutoRefineError as exc:
            phase_error = str(exc)

    r_work = statistics.get("r_work")
    r_free = statistics.get("r_free")
    numerical_success = (
        isinstance(r_work, float)
        and isinstance(r_free, float)
        and r_work < r_free
        and r_work < 0.30
    )
    if phase_error is not None:
        status = "AUTOREFINE_FAILED"
        message = phase_error
        checkpoint_status = "FAILED"
        usable = False
        exit_code = 2
    elif completed_returncode != 0 or output_model is None:
        status = "AUTOREFINE_FAILED"
        message = (
            f"Phenix refinement preflight failed with exit status {completed_returncode}"
            if preflight_failed
            else f"Phenix refinement failed with exit status {completed_returncode}"
        )
        checkpoint_status = "FAILED"
        usable = False
        exit_code = 2
    elif compatibility_error is not None:
        status = "AUTOREFINE_FAILED"
        message = compatibility_error
        checkpoint_status = "FAILED"
        usable = False
        exit_code = 2
    elif plan.fallback_is_error:
        status = "AUTOREFINE_ANOMALOUS_FALLBACK"
        message = (
            "Refinement completed with mean observations, but validated AutoSol phases "
            "were available and F(+)/F(-) amplitudes were missing; user action is required"
        )
        checkpoint_status = "REVIEW"
        usable = True
        exit_code = 2
    elif unused_files:
        status = "AUTOREFINE_REVIEW"
        message = ("Refinement completed, but phenix.refine did not use "
                   + ", ".join(Path(path).name for path in unused_files)
                   + ' (see "Files not used by program" in the log)')
        checkpoint_status = "REVIEW"
        usable = True
        exit_code = 0
    elif moved_fixed:
        status = "AUTOREFINE_REVIEW"
        message = ("Refinement completed, but atoms fixed with --fix-xyz moved: "
                   + ", ".join(f"{record['atom']} {record['shift']:.3f} A" for record in moved_fixed))
        checkpoint_status = "REVIEW"
        usable = True
        exit_code = 0
    elif terminal_geometry_audit["requires_review"] is True:
        status = "AUTOREFINE_REVIEW"
        message = (
            "Refinement completed, but declared terminal-phosphate geometry exceeds "
            "the Phenix geometry-restraint review threshold"
        )
        checkpoint_status = "REVIEW"
        usable = True
        exit_code = 0
    elif numerical_success:
        status = "AUTOREFINE_READY"
        message = "Numerical refinement criteria passed; inspect the model and maps"
        checkpoint_status = "SUCCESS"
        usable = True
        exit_code = 0
    else:
        status = "AUTOREFINE_REVIEW"
        message = "Refinement completed, but numerical acceptance criteria were not met"
        checkpoint_status = "REVIEW"
        usable = True
        exit_code = 0
    created = _now()
    phase_reference = (
        {
            **artifact_reference(verified_phase.path, run),
            "sha256": verified_phase.sha256,
            "size": verified_phase.size,
        }
        if verified_phase is not None and phase_error is None
        else None
    )
    if phase_reference is not None:
        phase_reference["labels"] = list(plan.phase_labels)
        phase_reference["source"] = "validated-autosol"
    checkpoint_payload = {
        "id": checkpoint_id,
        "parent": parent["id"],
        "kind": "refinement",
        "status": checkpoint_status,
        "usable": usable,
        "created_utc": created,
        "recipe": recipe,
        "phenix_version": selector_policy.phenix_version,
        "reflection_selector_mode": selector_policy.mode,
        "label": bookmark,   # --name
        "model": model_reference,
        # Keep observations authoritative across every branch; output MTZ is evidence only.
        "observations": parent.get("observations"),
        "phases": phase_reference or parent.get("phases"),
        "restraints": [
            *parent_restraint_records,
            *extra_restraint_references,
        ],
        **(
            {"terminal_geometry_protection": terminal_protection_record}
            if terminal_protection_record is not None
            else {}
        ),
        **({"fixed_xyz": [record["atom"] for record in fixed_records]} if fixed_records else {}),
        **(
            {"start_model": {"source": start_model_record["source"],
                             **file_reference(model)}}
            if start_model_record is not None
            else {}
        ),
        **(
            {"metal_coordination": [
                *kept_coordination,
                *({**record, "restraint": file_reference(coordination_path)}
                  for record in [*coordination_records, *carried_records]),
            ]}
            if kept_coordination or coordination_records or carried_records
            else {}
        ),
        "metrics": {
            key: value
            for key, value in statistics.items()
            if key not in {"cycle_series", "diagnostics"}
        },
        "compatibility": {
            **compatibility,
            "error": compatibility_error,
        },
        "outputs": output_references,
    }
    selected = auto_select_success and status == "AUTOREFINE_READY"
    try:
        append_checkpoint(run, registry, checkpoint_payload, select=selected, bookmark=bookmark)
    except CheckpointError as exc:
        raise AutoRefineError(str(exc)) from exc
    round_payload = {
        "status": status,
        "message": message,
        "created_utc": created,
        "checkpoint": checkpoint_id,
        "name": bookmark,   # --name: the checkpoint's name (bookmark)
        "parent_checkpoint": parent["id"],
        "selected_as_current": selected,
        "recipe": recipe,
        "phenix_version": selector_policy.phenix_version,
        "reflection_selector_mode": selector_policy.mode,
        "macro_cycles": macro_cycles,
        "processor_count": nproc,
        "command": command,
        "preflight_command": preflight_command,
        "fixed_xyz": fixed_records,   # --fix-xyz atoms: start and final coordinates
        "phenix_unused_files": unused_files,   # "Files not used by program" in the log
        "live": live_record,   # snapshots for nasolve show RUN --live (live/status.json)
        "parameters": str(parameters),
        "terminal_geometry_protection": terminal_protection_record,
        "inputs": {
            "model": str(model),
            "start_model": start_model_record,   # --model: original, copy, the model it replaced
            "authoritative_observations": str(observations),
            "observation_labels": list(plan.observation_labels),
            "free_r_label": plan.free_r_label,
            "free_r_test_value": plan.free_r_test_value,
            "phase_file": str(phase_file) if phase_file else None,
            "phase_labels": list(plan.phase_labels),
            "wavelength": plan.wavelength,
            "wavelength_source": json.loads(json.dumps(plan.wavelength_source)),
            "restraints": [str(path) for path in restraints],
            "extra_restraints": [
                str(path) for path in resolved_extra_restraints
            ],
            "user_restraints": user_restraint_records,   # --restraints: original and copy
            "metal_coordination": {   # --coordination
                "file": str(coordination_path) if coordination_path else None,
                "sites": coordination_records,
                "inherited": list(kept_coordination),
                # METAL=drop: removed from here on; carried: metals that shared a
                # restraint file with a dropped one, written again into "file".
                "dropped": list(coordination_drops["dropped"]),
                "carried": carried_records,
            },
        },
        "refinement": {
            "target": "automatic",
            "strategies": list(strategies),
            "anomalous": plan.anomalous,
            "anomalous_selections": list(selections),
            "anomalous_parameter_mode": anomalous_mode,
            "anomalous_groups": dict(anomalous_groups) if anomalous_groups else {},
            "anomalous_fallback": plan.anomalous_fallback,
            "use_experimental_phases": use_experimental_phases,
            "real_space_sites": real_space_sites,
            "adp_mode": adp_mode,
            "refine_occupancies": refine_occupancies,
            "refine_coordinates": refine_coordinates,
            "weights": {
                "optimize_xyz": refine_coordinates,
                "optimize_adp": adp_mode != "none",
                "wxc_scale": xyz_wxc_scale,
            },
            "ordered_solvent": False,
            "simulated_annealing": False,
        },
        "statistics": statistics,
        "acceptance": {
            "r_work_less_than_r_free": (
                r_work < r_free if isinstance(r_work, float) and isinstance(r_free, float) else False
            ),
            "r_work_less_than_0_30": r_work < 0.30 if isinstance(r_work, float) else False,
            "numerical_success": numerical_success,
            "terminal_geometry_review": terminal_geometry_audit["requires_review"],
            "visual_inspection_required": True,
        },
        "outputs": {
            "model": str(output_model) if output_model else None,
            "model_cif": str(model_cif) if model_cif else None,
            "reflection_cif": str(reflection_cif) if reflection_cif else None,
            "map_coefficients": str(map_coefficients) if map_coefficients else None,
            "refinement_reflections": str(output_reflections) if output_reflections else None,
            "final_geometry": str(final_geometry) if final_geometry else None,
            "metrics_tsv": str(round_directory / "metrics.tsv"),
            "log": str(log_path),
            "preflight_log": str(preflight_log),
        },
        "compatibility": compatibility,
        "phenix_exit_code": completed_returncode,
        "preflight_failed": preflight_failed,
    }
    report_path = round_directory / "report.json"
    _write_json(report_path, round_payload)
    _update_run_report(run, round_payload)
    return AutoRefineResult(
        status=status,
        message=message,
        exit_code=exit_code,
        run_directory=run,
        round_directory=round_directory,
        checkpoint_id=checkpoint_id,
        parent_checkpoint=str(parent["id"]),
        report_path=report_path,
        log_path=log_path,
        model_path=output_model,
        model_cif=model_cif,
        reflection_cif=reflection_cif,
        map_coefficients=map_coefficients,
        statistics=statistics,
        selected_as_current=selected,
        name=bookmark,
    )


__all__ = [
    "AutoRefineError",
    "AutoRefineResult",
    "DATA_MANAGER_FILE_SCOPED",
    "LEGACY_EXPLICIT",
    "ReflectionPlan",
    "ReflectionSelectorPolicy",
    "anomalous_selections",
    "anomalous_scatterer_diagnostics",
    "audit_terminal_phosphate_geometry",
    "build_refine_command",
    "build_reflection_plan",
    "resolve_refinement_wavelength",
    "execute_autorefine",
    "parse_refinement_statistics",
    "reflection_selector_policy",
    "validate_refined_model",
    "write_recipe_parameters",
    "write_terminal_phosphate_protection",
]
