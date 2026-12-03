#!/usr/bin/env python3
"""Run the OneZoneGCE Baba2023 notebooks with this DustEvoLib checkout."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from hashlib import sha256
from importlib.metadata import version
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from zipfile import BadZipFile, ZIP_DEFLATED, ZipFile


EXAMPLE = Path(__file__).resolve().parent
DUSTLIB = EXAMPLE.parents[1]
REPRODUCTION = "Baba2023_reproduction.ipynb"
COMPARISON = "Baba2023_dust_model_comparison.ipynb"
CACHE = Path("input/baba2023_dust_model_comparison.npz")
PARAM_DIR = Path("test1_NIa08")
YIELD_FILES = (
    "InputSNIIYieldModificationN13Ext.dat",
    "InputSNIaYieldModificationExt.dat",
)
MANIFEST = EXAMPLE / "observations.sha256"


def read_observations(source):
    """Load only the named inputs and verify them before writing anything."""
    archive = nullcontext() if source.is_dir() else ZipFile(source)
    files, errors = {}, []
    with archive as bundle:
        for line in MANIFEST.read_text().splitlines():
            digest, name = line.split(maxsplit=1)
            try:
                data = bundle.read(f"obs/{name}") if bundle else (source / name).read_bytes()
            except (FileNotFoundError, KeyError):
                errors.append(f"{name} (missing)")
                continue
            if sha256(data).hexdigest() != digest:
                errors.append(f"{name} (SHA-256 mismatch)")
            files[name] = data
    if errors:
        raise ValueError(f"Observation inputs in {source}:\n  " + "\n  ".join(errors))
    return files


def pack_observations(source, output):
    files = read_observations(source)
    with ZipFile(output, "x", compression=ZIP_DEFLATED) as bundle:
        for name, data in files.items():
            bundle.writestr(f"obs/{name}", data)
    print(f"Verified {len(files)} observation tables and wrote {output}", flush=True)


def git_output(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args], text=True).strip()


def stage_sources(onezone, revision, output):
    # Only stage tracked GCE/CELib source and fiducial parameters at the recorded revision.
    with tempfile.TemporaryFile() as archive:
        subprocess.run(
            ["git", "-C", str(onezone), "archive", revision, "src", str(PARAM_DIR)],
            stdout=archive, check=True,
        )
        archive.seek(0)
        subprocess.run(["tar", "-xf", "-"], stdin=archive, cwd=output, check=True)


def configure(notebook, **settings):
    for name, value in settings.items():
        assignment = re.compile(rf"^{name} = .+$", re.MULTILINE)
        matches = [cell for cell in notebook.cells
                   if cell.cell_type == "code" and assignment.search(cell.source)]
        if len(matches) != 1:
            raise ValueError(f"Expected one notebook configuration assignment for {name}")
        matches[0].source = assignment.sub(lambda _: f"{name} = {value!r}", matches[0].source)


def execute_notebook(notebook, output, filename, return_variable=None):
    import matplotlib
    import nbformat
    from IPython.utils.capture import capture_output
    from ipykernel.inprocess.manager import InProcessKernelManager
    from matplotlib_inline.backend_inline import configure_inline_support

    print(f"Executing {filename}", flush=True)
    manager = InProcessKernelManager()
    manager.start_kernel()
    shell = manager.kernel.shell
    matplotlib.use("module://matplotlib_inline.backend_inline", force=True)
    configure_inline_support(shell, "module://matplotlib_inline.backend_inline")
    matplotlib.rcdefaults()
    previous = Path.cwd()
    try:
        os.chdir(output)
        for index, cell in enumerate(notebook.cells, start=1):
            if cell.cell_type != "code":
                continue
            cell.execution_count = shell.execution_count
            with capture_output() as captured:
                result = shell.run_cell(cell.source, store_history=True)
            if not result.success:
                raise RuntimeError(f"{filename}, cell {index}:\n{captured.stdout}{captured.stderr}".rstrip()) from (
                    result.error_before_exec or result.error_in_exec
                )
            cell.outputs = [
                nbformat.v4.new_output("stream", name=name, text=stream)
                for name, stream in (("stdout", captured.stdout), ("stderr", captured.stderr)) if stream
            ] + [
                nbformat.v4.new_output("display_data", data=item.data, metadata=item.metadata)
                for item in captured.outputs
            ]
        notebook_path = output / filename
        nbformat.validate(notebook)
        nbformat.write(notebook, notebook_path)
        print(f"Wrote {notebook_path}", flush=True)
        return shell.user_ns.get(return_variable)
    finally:
        os.chdir(previous)
        manager.shutdown_kernel()


def model_plan(cache, standard, all_cases):
    """Map notebook inputs to distinct OneZoneGCE runs."""
    import numpy as np

    settings = {}
    by_parameters = {}

    def case(name, *, cnm=0, iron=0, h2=0, cnm_fraction=0.2, protected=0.7, co=0.2):
        parameters = {
            "OZDustModel": "Zhukovska2008",
            "OZDustZ16CNM": cnm,
            "OZDustZ18Iron": iron,
            "OZDustZ08UseH2": h2,
            "OZDustCNMFraction": float(cnm_fraction),
            "OZDustProtectedIronFraction": float(protected),
            "OZDustZ08COFraction": float(co),
        }
        key = tuple(parameters.values())
        if key not in by_parameters:
            by_parameters[key] = f"runs/{name}/results"
            settings[name] = parameters
        return by_parameters[key]

    linked_base = case("zhukovska_h2", h2=1)
    linked_extended = case("zhukovska_h2_ext", cnm=1, iron=1, h2=1)
    config = {"GROWTH_RESULT_DIRS": {
        "standard": standard, "zhukovska_h2": linked_base, "zhukovska_h2_ext": linked_extended,
    }}
    if all_cases:
        base = case("zhukovska2008")
        extended = case("zhukovska", cnm=1, iron=1)
        config["RESULT_DIRS"] = {
            "standard": standard, "zhukovska2008": base,
            "zhukovska2016": case("zhukovska2016", cnm=1),
            "zhukovska2018": case("zhukovska2018", iron=1),
            "zhukovska": extended,
        }

        def extended_case(fraction, protected, co=0.2, h2=0):
            name = f"cnm-{fraction:g}_iron-{protected:g}_co-{co:g}_h2-{h2}"
            return case(name, cnm=1, iron=1, h2=h2, cnm_fraction=fraction, protected=protected, co=co)

        with np.load(cache, allow_pickle=False) as data:
            config["SWEEP_RESULT_DIRS"] = [extended_case(*row) for row in data["sweep_settings"]]
            config["CO_SWEEP_RESULT_DIRS"] = [extended_case(*row) for row in data["co_sweep_settings"]]
        config["H2_RESULT_DIRS"] = {
            "z08": {"fixed": base, "h2": linked_base},
            "extensions": {"fixed": extended, "h2": linked_extended},
            "tuned": {
                "fixed": extended_case(0.02, 0.7, 0.24),
                "h2": extended_case(0.02, 0.7, 0.24, h2=1),
            },
        }
    return settings, config


def write_parameters(destination, template, **overrides):
    lines = [line for line in template.splitlines() if not overrides.keys() & line.split()[:1]]
    lines.extend(f"{key} {value}" for key, value in overrides.items())
    destination.write_text("\n".join(lines) + "\n")


def run_models(output, settings, jobs):
    original = output / PARAM_DIR
    template = (original / "param.txt").read_text()

    def run(item):
        name, switches = item
        work = output / "runs" / name
        work.mkdir(parents=True)
        (work / "out").mkdir()
        for filename in YIELD_FILES:
            shutil.copyfile(original / filename, work / filename)
        write_parameters(work / "param.txt", template, OutDir="results", **switches)
        print(f"Running {name}", flush=True)
        log_path = work / "run.log"
        with log_path.open("w") as log:
            result = subprocess.run([str(output / "src/ghz.out"), "param.txt"],
                                    cwd=work, stdout=log, stderr=subprocess.STDOUT)
        if result.returncode or not (work / "results/evolGCE.dat").is_file():
            raise RuntimeError(f"{name} failed ({result.returncode}). See {log_path}")
        print(f"Finished {name}", flush=True)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for _ in pool.map(run, settings.items()):
            pass


def run(args):
    import nbformat

    onezone, output = args.onezone.resolve(), args.output.resolve()
    recalculate = args.mode != "cached"
    files = [COMPARISON, CACHE]
    if recalculate:
        files.append(REPRODUCTION)
    missing = [str(onezone / file) for file in files if not (onezone / file).is_file()]
    if missing:
        raise FileNotFoundError("The companion OneZoneGCE checkout is missing:\n  " + "\n  ".join(missing))
    if output.exists():
        raise FileExistsError(f"Use a new output directory: {output}")

    revision = git_output(onezone, "rev-parse", "--verify", "HEAD")
    inputs = {file: (onezone / file).read_bytes() for file in files}
    observations = read_observations(args.observations) if recalculate else {}
    output.mkdir(parents=True)
    (output / CACHE.parent).mkdir()
    (output / CACHE).write_bytes(inputs[CACHE])
    os.environ.setdefault("MPLCONFIGDIR", str(output / ".mplconfig"))
    provenance = {
        "mode": args.mode,
        "onezone_commit": revision,
        "dustlib_commit": git_output(DUSTLIB, "rev-parse", "--verify", "HEAD"),
        "dustlib_source_changes": git_output(DUSTLIB, "status", "--porcelain", "--", "Makefile", "src", "include"),
        "python_version": sys.version.split()[0],
        "python_packages": {name: version(name) for name in (
            "astropy", "ipykernel", "matplotlib", "matplotlib-inline", "nbformat", "numpy", "pandas",
        )},
        "input_sha256": {str(file): sha256(data).hexdigest() for file, data in inputs.items()},
        "observations_sha256": {name: sha256(data).hexdigest() for name, data in observations.items()},
    }
    provenance_path = output / "provenance.json"
    provenance_path.write_text(json.dumps(provenance, indent=2) + "\n")

    comparison = nbformat.reads(inputs[COMPARISON].decode("utf-8"), as_version=4)
    config = dict(EXPORT_DIR="figures/dust_model_comparison", RESULT_DIRS=None,
                  SWEEP_RESULT_DIRS=None, CO_SWEEP_RESULT_DIRS=None,
                  H2_RESULT_DIRS=None, GROWTH_RESULT_DIRS=None)
    if recalculate:
        stage_sources(onezone, revision, output)
        # The comparison checks the logged model name, even for the default Elemental case.
        param_file = output / PARAM_DIR / "param.txt"
        write_parameters(param_file, param_file.read_text(), OZDustModel="Standard")
        for name, data in observations.items():
            path = output / "obs" / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)

        os.environ["DUSTLIB_DIR"] = str(DUSTLIB)
        library_dirs = []
        for prefix in (args.gsl_root, args.pgplot_root):
            if prefix:
                library_dirs.extend(str(prefix.resolve() / lib) for lib in ("lib", "lib64"))
        if library_dirs:
            if os.environ.get("LD_LIBRARY_PATH"):
                library_dirs.append(os.environ["LD_LIBRARY_PATH"])
            os.environ["LD_LIBRARY_PATH"] = os.pathsep.join(library_dirs)
        if args.pgplot_root:
            os.environ.setdefault("PGPLOT_DIR", str(args.pgplot_root.resolve() / "lib/pgplot5"))
        # CELib's build stamps its source revision using a git lookup by default.
        build_variable = f"GIT_VERSION={revision}"
        os.environ["MAKEFLAGS"] = f"{os.environ.get('MAKEFLAGS', '')} {build_variable}".strip()
        reproduction = nbformat.reads(inputs[REPRODUCTION].decode("utf-8"), as_version=4)
        configure(reproduction, PROJECT_DIR_OVERRIDE=None, SOURCE_DIR_OVERRIDE=None,
                  OBS_ROOT_OVERRIDE=".", BUILD_CELIB=True, BUILD_GCE=True, RUN_MODEL=True,
                  SAVE_FIGURES=True, GSL_ROOT=str(args.gsl_root.resolve()) if args.gsl_root else None,
                  PGPLOT_ROOT=str(args.pgplot_root.resolve()) if args.pgplot_root else None)
        standard = execute_notebook(reproduction, output, REPRODUCTION, return_variable="OUTPUT_DIR")
        settings, raw_config = model_plan(output / CACHE, str(standard.relative_to(output)), args.mode == "all")
        provenance.update(model_overrides={"standard": {"OZDustModel": "Standard"}, **settings},
                          comparison_inputs=raw_config)
        provenance_path.write_text(json.dumps(provenance, indent=2) + "\n")
        run_models(output, settings, args.jobs)
        config.update(raw_config)

    configure(comparison, **config)
    execute_notebook(comparison, output, COMPARISON)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    pack = commands.add_parser("pack-observations", help="Verify and package the notebook's observation tables")
    pack.add_argument("--observations", type=Path, required=True, help="The source obs/ directory")
    pack.add_argument("--output", type=Path, required=True, help="A new ZIP file")
    launch = commands.add_parser("run", help="Run the comparison notebook or both notebooks")
    launch.add_argument("--onezone", type=Path, required=True, help="Companion OneZoneGCE Git checkout")
    launch.add_argument("--observations", type=Path, help="Verified obs/ directory or packed ZIP")
    launch.add_argument("--output", type=Path, required=True, help="A new output directory")
    launch.add_argument("--mode", choices=("cached", "main", "all"), default="main")
    launch.add_argument("--gsl-root", type=Path, help="Custom GSL installation prefix")
    launch.add_argument("--pgplot-root", type=Path, help="Custom PGPLOT installation prefix")
    launch.add_argument("--jobs", type=int, default=1, help="Number of concurrent OneZoneGCE variants")
    args = parser.parse_args()
    try:
        if args.command == "pack-observations":
            pack_observations(args.observations, args.output)
        else:
            if args.mode != "cached" and args.observations is None:
                launch.error("--observations is required for main and all")
            if args.jobs < 1:
                launch.error("--jobs must be positive")
            run(args)
    except (BadZipFile, OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"Error: {error}\n")


if __name__ == "__main__":
    main()
