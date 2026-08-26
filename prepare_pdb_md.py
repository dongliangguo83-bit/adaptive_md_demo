#!/usr/bin/env python3
"""Prepare a solvated OpenMM system from a PDB entry, without running MD.

This is the preparation half of the AdaptiveMD workflow.  It downloads (or
accepts) one PDB structure, makes a conservative single-model/altloc-clean
input, adds missing atoms and hydrogens when PDBFixer is available, solvates
and ionises it with OpenMM Modeller, and writes the exact OpenMM XML inputs
needed by ``1_setup_project.py``.

No trajectory, checkpoint, or simulation is created by this script.  The
output directory is therefore safe to build in a small storage sandbox.

Examples
--------
    # Typical protein entry; writes prepared/1ubq/
    python prepare_pdb_md.py --pdb-id 1UBQ

    # Use the result in AdaptiveMD (the next command would start MD)
    python 1_setup_project.py --project 1ubq-md \
        --prepared-dir prepared/1ubq

    # Validate/download only when OpenMM is not installed yet
    python prepare_pdb_md.py --pdb-id 1UBQ --plan-only

The default policy removes crystallographic waters, ions, and ligands before
solvation.  This is intentional: an arbitrary ligand cannot be parameterised
by an Amber protein force field.  Use a specialised ligand workflow and
``--keep-heterogens`` only when the retained components have compatible
parameters.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import tempfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen


PDB_ID_RE = re.compile(r"^[A-Za-z0-9]{4}$")
RCSB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"
SCHEMA_VERSION = 1


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _record(line: str) -> str:
    return line[:6].strip()


def inspect_pdb(path: Path) -> dict:
    """Return cheap, dependency-free diagnostics for a PDB file."""
    atom_count = 0
    hetatm_count = 0
    models = 0
    active_model = None
    chains = set()
    residues = set()
    altlocs = Counter()
    atoms_by_element = Counter()
    has_box = False

    with path.open(errors="replace") as handle:
        for line in handle:
            rec = _record(line)
            if rec == "MODEL":
                # Entries use both MODEL 0 and MODEL 1.  The first MODEL
                # record, rather than its printed number, is what matters.
                models += 1
                active_model = models
            elif rec == "ENDMDL":
                active_model = None
            elif rec == "CRYST1":
                has_box = True
            elif rec in ("ATOM", "HETATM"):
                if active_model not in (None, 1):
                    continue
                atom_count += 1
                if rec == "HETATM":
                    hetatm_count += 1
                chains.add(line[21].strip() or "_")
                residues.add((line[21].strip() or "_", line[22:26].strip(),
                              line[26].strip(), line[17:20].strip()))
                altloc = line[16].strip()
                if altloc:
                    altlocs[altloc] += 1
                element = line[76:78].strip().upper()
                if element:
                    atoms_by_element[element] += 1

    if models == 0:
        models = 1
    return {
        "atom_count_first_model": atom_count,
        "hetatm_count_first_model": hetatm_count,
        "model_count": models,
        "chains_first_model": sorted(chains),
        "residue_count_first_model": len(residues),
        "alternate_locations": dict(sorted(altlocs.items())),
        "elements_first_model": dict(sorted(atoms_by_element.items())),
        "has_cryst1_box": has_box,
    }


def normalize_pdb(source: Path, destination: Path, keep_heterogens: bool = False) -> dict:
    """Keep the first model and preferred altloc, and optionally drop HETATM.

    PDB entries often contain NMR models, alternate side-chain locations and
    crystallographic components.  OpenMM should see one unambiguous starting
    structure.  The operation is deliberately text based so it also works as
    a useful preflight when OpenMM is not installed.
    """
    first_model = True
    model_seen = False
    model_count = 0
    # key -> (alternate-location rank, output-list index); blank is preferred
    selected_atoms = {}
    dropped = Counter()
    output = []
    seen_coordinates = False

    with source.open(errors="replace") as handle:
        for raw in handle:
            line = raw.rstrip("\n\r")
            rec = _record(line)

            if rec == "MODEL":
                model_seen = True
                model_count += 1
                # Do not assume the entry numbers its first model as 1.
                first_model = model_count == 1
                if first_model:
                    output.append(line)
                continue
            if rec == "ENDMDL":
                if first_model:
                    output.append(line)
                first_model = False
                continue

            if rec in ("ATOM", "HETATM"):
                if model_seen and not first_model:
                    dropped["extra_model_atom"] += 1
                    continue
                seen_coordinates = True
                if rec == "HETATM" and not keep_heterogens:
                    dropped["hetero_atom"] += 1
                    continue
                altloc = line[16].strip() if len(line) > 16 else ""
                if altloc not in ("", "A", "1"):
                    dropped["alternate_location"] += 1
                    continue
                # A blank alternate location is preferred over A.  The key is
                # enough to prevent a duplicate atom when both are present.
                key = (line[21], line[22:26], line[26], line[12:16].strip())
                rank = 0 if not altloc else 1
                if key in selected_atoms:
                    previous_rank, previous_index = selected_atoms[key]
                    if rank < previous_rank:
                        fixed = list(line)
                        fixed[16] = " "
                        output[previous_index] = "".join(fixed)
                        selected_atoms[key] = (rank, previous_index)
                    else:
                        dropped["duplicate_altloc"] += 1
                    continue
                if altloc:
                    fixed = list(line)
                    fixed[16] = " "
                    line = "".join(fixed)
                selected_atoms[key] = (rank, len(output))
                output.append(line)
                continue

            # Keep sequence and crystallographic metadata for PDBFixer and
            # keep TER/END for parsers.  Drop MODEL bookkeeping above only.
            if not seen_coordinates or rec in ("CRYST1", "TER", "END"):
                output.append(line)

    if not selected_atoms:
        raise ValueError("no ATOM records found in %s" % source)

    # Make sure there is a clean terminal record even when the source was
    # truncated.  PDBFile does not require END, but it makes the artifact
    # easier to inspect and archive.
    if not output or _record(output[-1]) != "END":
        output.append("END")
    destination.write_text("\n".join(output) + "\n")
    return {
        "kept_atom_count": len(selected_atoms),
        "dropped_records": dict(sorted(dropped.items())),
    }


def _strip_heterogens(source: Path, destination: Path) -> None:
    """Write an ATOM-only view for the no-PDBFixer fallback."""
    kept = []
    with source.open(errors="replace") as handle:
        for line in handle:
            if _record(line) != "HETATM":
                kept.append(line.rstrip("\n\r"))
    destination.write_text("\n".join(kept) + "\n")


def download_pdb(pdb_id: str, destination: Path, timeout: int = 30) -> str:
    """Download a PDB file from RCSB and return its URL."""
    url = RCSB_URL.format(pdb_id=pdb_id.upper())
    request = Request(url, headers={"User-Agent": "adaptive-md-demo/1.0"})
    try:
        with urlopen(request, timeout=timeout) as response, destination.open("wb") as out:
            for block in iter(lambda: response.read(1024 * 1024), b""):
                out.write(block)
    except (HTTPError, URLError, TimeoutError, OSError) as exc:
        raise RuntimeError("could not download %s: %s" % (url, exc)) from exc
    if destination.stat().st_size == 0:
        raise RuntimeError("RCSB returned an empty file for PDB ID %s" % pdb_id)
    return url


def _load_openmm():
    try:
        from openmm import XmlSerializer, LangevinIntegrator, MonteCarloBarostat
        from openmm.app import PDBFile, ForceField, Modeller, PME, HBonds
        from openmm.unit import bar, kelvin, molar, nanometer, picosecond
    except ImportError as exc:
        raise RuntimeError(
            "OpenMM is required to build system.xml; install requirements.txt "
            "in the project virtualenv, or rerun with --plan-only"
        ) from exc
    return {
        "XmlSerializer": XmlSerializer,
        "LangevinIntegrator": LangevinIntegrator,
        "MonteCarloBarostat": MonteCarloBarostat,
        "PDBFile": PDBFile,
        "ForceField": ForceField,
        "Modeller": Modeller,
        "PME": PME,
        "HBonds": HBonds,
        "bar": bar,
        "kelvin": kelvin,
        "molar": molar,
        "nanometer": nanometer,
        "picosecond": picosecond,
    }


def _prepare_openmm(normalized: Path, output: Path, args: argparse.Namespace) -> dict:
    """Build solvated topology and serialized OpenMM objects."""
    om = _load_openmm()
    PDBFile = om["PDBFile"]
    ForceField = om["ForceField"]
    Modeller = om["Modeller"]

    forcefield_files = [args.protein_forcefield, args.water_forcefield]
    forcefield = ForceField(*forcefield_files)

    fixer_used = False
    fixer_missing_atoms = None
    fixer_missing_residues = None
    try:
        from pdbfixer import PDBFixer
    except ImportError:
        PDBFixer = None

    if PDBFixer is None and args.add_missing_residues:
        raise RuntimeError(
            "--add-missing-residues requires PDBFixer; install it from conda-forge"
        )

    if PDBFixer is not None:
        fixer = PDBFixer(filename=str(normalized))
        # Convert residues such as MSE before discarding solvent/ions/ligands.
        # This preserves the useful part of many crystallographic protein PDBs.
        if not args.keep_heterogens:
            fixer.findNonstandardResidues()
            fixer.replaceNonstandardResidues()
            fixer.removeHeterogens(keepWater=False)
        fixer.findMissingResidues()
        fixer_missing_residues = sum(len(v) for v in fixer.missingResidues.values())
        if not args.add_missing_residues:
            # Adding an unresolved crystallographic loop is a modelling
            # choice, not a harmless cleanup.  Leave it out unless explicit.
            fixer.missingResidues = {}
        fixer.findMissingAtoms()
        fixer_missing_atoms = sum(len(v) for v in fixer.missingAtoms.values())
        fixer.addMissingAtoms()
        fixer.addMissingHydrogens(pH=args.ph)
        topology, positions = fixer.topology, fixer.positions
        fixer_used = True
    else:
        source_for_openmm = normalized
        if not args.keep_heterogens:
            source_for_openmm = normalized.with_name("protein-only.pdb")
            _strip_heterogens(normalized, source_for_openmm)
        pdb = PDBFile(str(source_for_openmm))
        topology, positions = pdb.topology, pdb.positions

    modeller = Modeller(topology, positions)
    if not fixer_used:
        # This also handles ordinary RCSB protein PDBs that omit all H atoms.
        modeller.addHydrogens(forcefield, pH=args.ph)

    modeller.addSolvent(
        forcefield,
        model=args.water_model,
        padding=args.padding * om["nanometer"],
        ionicStrength=args.ionic_strength * om["molar"],
        neutralize=True,
    )

    prepared_pdb = output / "topology.pdb"
    with prepared_pdb.open("w") as handle:
        PDBFile.writeFile(modeller.topology, modeller.positions, handle,
                          keepIds=True)

    system_kwargs = {
        "nonbondedMethod": om["PME"],
        "nonbondedCutoff": 1.0 * om["nanometer"],
        "constraints": om["HBonds"],
        "rigidWater": True,
        "removeCMMotion": True,
    }
    system = forcefield.createSystem(modeller.topology, **system_kwargs)
    if args.ensemble == "npt":
        system.addForce(om["MonteCarloBarostat"](
            args.pressure * om["bar"], args.temperature * om["kelvin"],
            args.barostat_frequency))

    # OpenMM's time unit here is picoseconds.  Keeping the input in ps avoids
    # the common 0.002 fs vs 2 fs unit error.
    integrator = om["LangevinIntegrator"](
        args.temperature * om["kelvin"],
        args.friction / om["picosecond"],
        args.timestep_ps * om["picosecond"],
    )

    (output / "system.xml").write_text(om["XmlSerializer"].serialize(system))
    (output / "integrator.xml").write_text(
        om["XmlSerializer"].serialize(integrator))

    n_atoms = modeller.topology.getNumAtoms()
    n_particles = system.getNumParticles()
    if n_atoms != n_particles:
        raise RuntimeError(
            "prepared topology/system mismatch: %d atoms vs %d particles"
            % (n_atoms, n_particles))
    box = modeller.topology.getPeriodicBoxVectors()
    if box is None:
        raise RuntimeError("solvation did not create periodic box vectors")

    return {
        "pdbfixer_used": fixer_used,
        "missing_residues_detected": fixer_missing_residues,
        "missing_atoms_detected": fixer_missing_atoms,
        "atom_count": n_atoms,
        "particle_count": n_particles,
        "residue_count": modeller.topology.getNumResidues(),
        "chain_count": modeller.topology.getNumChains(),
        "water_residue_count": sum(
            1 for r in modeller.topology.residues()
            if r.name.upper() in ("HOH", "WAT", "TIP3", "TIP3P")),
        "periodic": True,
    }


def _default_output(args: argparse.Namespace) -> Path:
    if args.output_dir:
        return Path(args.output_dir).expanduser().resolve()
    identifier = args.pdb_id.lower() if args.pdb_id else Path(args.input).stem.lower()
    return Path("prepared") / identifier


def _write_manifest(output: Path, manifest: dict) -> None:
    temporary = output / ".manifest.json.tmp"
    temporary.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    os.replace(temporary, output / "manifest.json")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--pdb-id", help="four-character RCSB PDB identifier")
    source.add_argument("--input", help="local PDB file instead of downloading")
    parser.add_argument("--output-dir", help="output directory (default: prepared/<id>)")
    parser.add_argument("--force", action="store_true",
                        help="replace files generated by an earlier preparation")
    parser.add_argument("--plan-only", action="store_true",
                        help="download/normalise/validate, but do not import OpenMM")
    parser.add_argument("--keep-heterogens", action="store_true",
                        help="retain HETATM records (requires compatible force-field parameters)")
    parser.add_argument("--add-missing-residues", action="store_true",
                        help="let PDBFixer model unresolved crystallographic residues")
    parser.add_argument("--ph", type=float, default=7.0)
    parser.add_argument("--padding", type=float, default=1.0,
                        help="solvent padding in nm (default: 1.0)")
    parser.add_argument("--ionic-strength", type=float, default=0.15,
                        help="salt concentration in mol/L (default: 0.15)")
    parser.add_argument("--water-model", default="tip3p",
                        choices=["tip3p", "spce", "tip4pew"],
                        help="OpenMM Modeller water model")
    parser.add_argument("--protein-forcefield", default="amber14-all.xml")
    parser.add_argument("--water-forcefield", default="amber14/tip3p.xml")
    parser.add_argument("--ensemble", choices=["nvt", "npt"], default="npt")
    parser.add_argument("--temperature", type=float, default=300.0, help="K")
    parser.add_argument("--pressure", type=float, default=1.0, help="bar for NPT")
    parser.add_argument("--barostat-frequency", type=int, default=25)
    parser.add_argument("--friction", type=float, default=1.0,
                        help="Langevin friction in 1/ps")
    parser.add_argument("--timestep-ps", type=float, default=0.002,
                        help="integrator timestep in ps (default: 0.002 = 2 fs)")
    parser.add_argument("--output-stride", type=int, default=100,
                        help="native MD steps between saved frames; recorded in manifest")
    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    if args.pdb_id and not PDB_ID_RE.fullmatch(args.pdb_id):
        raise SystemExit("--pdb-id must be exactly four letters/digits")
    if args.padding <= 0 or args.ionic_strength < 0 or args.timestep_ps <= 0:
        raise SystemExit("padding, timestep must be positive; ionic strength cannot be negative")
    if args.temperature <= 0 or args.pressure <= 0 or args.friction <= 0:
        raise SystemExit("temperature, pressure and friction must be positive")
    if not 0 <= args.ph <= 14:
        raise SystemExit("pH must be between 0 and 14")
    if args.output_stride < 1 or args.barostat_frequency < 1:
        raise SystemExit("output-stride and barostat-frequency must be positive")

    output = _default_output(args)
    output.mkdir(parents=True, exist_ok=True)
    generated = ["topology.pdb", "system.xml", "integrator.xml", "manifest.json"]
    if not args.force and any((output / name).exists() for name in generated):
        raise SystemExit(
            "%s already contains a prepared system; use a new --output-dir "
            "or pass --force" % output)

    source_path = output / "source.pdb"
    if args.pdb_id:
        source_url = download_pdb(args.pdb_id, source_path)
        pdb_id = args.pdb_id.upper()
    else:
        source_url = None
        source = Path(args.input).expanduser().resolve()
        if not source.is_file():
            raise SystemExit("input PDB does not exist: %s" % source)
        source_path.write_bytes(source.read_bytes())
        pdb_id = source.stem.upper()

    source_info = inspect_pdb(source_path)
    if source_info["atom_count_first_model"] == 0:
        raise SystemExit("source contains no coordinate records: %s" % source_path)

    with tempfile.TemporaryDirectory(prefix="admd-prepare-") as tmp:
        normalized = Path(tmp) / "normalized.pdb"
        # Keep HETATM in this temporary input so PDBFixer can convert
        # non-standard amino acids (for example MSE) before the default
        # protein-only cleanup.  The no-PDBFixer fallback strips them below.
        normalization = normalize_pdb(source_path, normalized, keep_heterogens=True)
        normalization["heterogen_policy"] = (
            "kept" if args.keep_heterogens else "removed_after_nonstandard_conversion")
        normalization["source_hetatm_count_first_model"] = source_info[
            "hetatm_count_first_model"]
        normalization["hetero_cleanup_requested"] = not args.keep_heterogens

        warnings = []
        if source_info["model_count"] > 1:
            warnings.append("multiple models found; only the first model is used")
        if source_info["alternate_locations"]:
            warnings.append("alternate locations found; blank/A/1 preference is used")
        if not source_info["has_cryst1_box"]:
            warnings.append("source has no CRYST1 box; Modeller will create a periodic box")
        if source_info["hetatm_count_first_model"] and not args.keep_heterogens:
            warnings.append("HETATM components are removed unless separately parameterised")

        manifest = {
            "schema_version": SCHEMA_VERSION,
            "status": "source-validated",
            "pdb_id": pdb_id,
            "preflight_warnings": warnings,
            "source": {
                "url": source_url,
                "file": "source.pdb",
                "sha256": _sha256(source_path),
                "inspection": source_info,
            },
            "normalization": normalization,
            "parameters": {
                "protein_forcefield": args.protein_forcefield,
                "water_forcefield": args.water_forcefield,
                "water_model": args.water_model,
                "padding_nm": args.padding,
                "ionic_strength_molar": args.ionic_strength,
                "ph": args.ph,
                "ensemble": args.ensemble,
                "temperature_k": args.temperature,
                "pressure_bar": args.pressure,
                "barostat_frequency": args.barostat_frequency,
                "friction_per_ps": args.friction,
                "timestep_ps": args.timestep_ps,
                "timestep_fs": args.timestep_ps * 1000.0,
            },
            "storage_policy": {
                "output_stride_native_steps": args.output_stride,
                "trajectory_files_created": False,
                "note": "Preparation creates no MD trajectories; master and analysis outputs use this stride when setup runs.",
            },
            "created_utc": datetime.now(timezone.utc).isoformat(),
        }

        if args.plan_only:
            manifest["next_step"] = (
                "Install OpenMM (and optionally PDBFixer), then rerun without --plan-only"
            )
        else:
            try:
                manifest["system"] = _prepare_openmm(normalized, output, args)
            except Exception as exc:
                # Preserve the small source artifact and an actionable
                # manifest rather than leaving an unexplained partial run.
                manifest["status"] = "source-ready"
                manifest["build_error"] = "%s: %s" % (type(exc).__name__, exc)
                manifest["next_step"] = (
                    "Install the dependencies and rerun with --force"
                )
                _write_manifest(output, manifest)
                raise SystemExit(str(exc))
            manifest["status"] = "prepared"
            manifest["artifacts"] = {
                filename: {
                    "bytes": (output / filename).stat().st_size,
                    "sha256": _sha256(output / filename),
                }
                for filename in ("topology.pdb", "system.xml", "integrator.xml")
            }
            manifest["next_step"] = (
                "Run 1_setup_project.py --prepared-dir %s before starting MD"
                % output
            )

        _write_manifest(output, manifest)

    print("PDB source       : %s" % source_path)
    print("Output directory  : %s" % output)
    print("Source atoms      : %d (first model)" % source_info["atom_count_first_model"])
    print("Dropped records  : %s" % normalization["dropped_records"])
    if manifest["status"] == "prepared":
        print("Prepared atoms    : %d" % manifest["system"]["atom_count"])
        print("System/integrator: system.xml, integrator.xml")
        print("No MD was run; no trajectory files were created.")
    else:
        print("Status            : %s" % manifest["status"])
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (RuntimeError, ValueError) as exc:
        raise SystemExit("ERROR: %s" % exc)
