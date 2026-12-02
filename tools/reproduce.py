#!/usr/bin/env python3
"""Compute cPDs from graph definitions or raw molecular logs and draw the paper figures."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
PROGRAMS = ROOT / "programs"
PLOT = ROOT / "tools/render_publication_cpd.py"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(path, expected):
    if sha(path) != expected:
        raise ValueError(f"SHA-256 mismatch: {path}")


def cpd_text(case, degree):
    if case.startswith("molecules/"):
        return f"{Path(case).name}_CPD_{degree}.txt"
    return f"cpd_H{degree}.txt"


def check_executable(binary, locked, cases, checksums):
    actual = sha(binary)
    if actual != locked:
        # Different compilers can produce different binaries from the pinned source.
        # Exercise the executable on the archived filtration of every release case.
        for case in cases:
            filtration = ROOT / case / "CPD_input.txt"
            verify(filtration, checksums[case + "/CPD_input.txt"])
            for degree in (0, 1):
                result = subprocess.run([str(binary), str(filtration), str(degree)],
                                        check=True, stdout=subprocess.PIPE)
                if hashlib.sha256(result.stdout).hexdigest() != checksums[case + "/" + cpd_text(case, degree)]:
                    raise ValueError(f"RuCPD output differs for {case}, H{degree}")
    return actual


def calculate(case, dest, binary, plot_python, env, log):
    name = dest.name
    molecule = case.startswith("molecules/")
    def run(argv, cwd=dest, stdout=log):
        subprocess.run([str(x) for x in argv], cwd=cwd, env=env, check=True,
                       stdout=stdout, stderr=log)

    def mkpd(folder, prefix):
        run([sys.executable, PROGRAMS / "prepare_simplex.py",
             prefix + "_EQ_list.log", prefix + "_TS_list.log"], cwd=folder)

    if molecule:
        parent = dest / name
        mkpd(parent, name + "_ADDF")
        updater = {"HCOOH":"update_skipped_TS_v2.py", "HCOSH":"update_skipped_TS_v3.py"}[name]
        run([sys.executable, PROGRAMS / updater], cwd=parent)
        run([sys.executable, PROGRAMS / "MK_CRRM_v5.py", f"{name}/{name}_ADDF_EQ_list.log",
             f"{name}/{name}_ADDF_TS_list.log", f"{name}/skipped_TS_updated.log", "."])
        upper = name
    else:
        upper = "PART"
        mkpd(dest / upper, "MODEL")
    mkpd(dest, "CRRM")
    run([sys.executable, PROGRAMS / "MK_CPD_input.py", "simplex_data.txt", upper + "/simplex_data.txt"])
    artifacts = ["CPD_input.txt"]
    for degree in (0, 1):
        text = cpd_text(case, degree)
        with (dest / text).open("xb") as stream:
            run([binary, "CPD_input.txt", degree], stdout=stream)
        if molecule:
            stem = Path(text).stem
            image = stem + "_layer.png"
            run([plot_python, PLOT, text, "--unit", "none", "--no-infinity", "--output", image])
            energy = stem + "_E.txt"
            energy_plot = stem + "_E_layer.png"
            run([sys.executable, PROGRAMS / "convert_laddertoE.py", text, "CPD_input.txt", energy])
            run([plot_python, PLOT, energy, "--output", energy_plot])
            artifacts.extend([energy, energy_plot])
        else:
            image = f"cpd_H{degree}.png"
            maximum = 6 if case.startswith("models/triangle/") else 11
            run([plot_python, PLOT, text, "--model-axis-max", maximum, "--output", image])
        artifacts.extend([text, image])
    return artifacts


def main():
    manifest = json.loads((ROOT / "input-manifest.json").read_text())
    cases = manifest["cases"]
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--rucpd", required=True, type=Path, help="Pinned-source rucpd-cpd executable")
    cli.add_argument("--plot-python", required=True, type=Path, help="Python with requirements-rendering.txt")
    cli.add_argument("--output", required=True, type=Path, help="New directory outside the release")
    cli.add_argument("--case", action="append", choices=sorted(cases), help="Repeat for several cases. Default: all.")
    args = cli.parse_args()
    selected = list(dict.fromkeys(args.case or cases))
    out = args.output.resolve()
    if out == ROOT or ROOT in out.parents or out.exists():
        cli.error("--output must be a new directory outside the release")
    binary = args.rucpd.resolve(strict=True)
    plot_python = args.plot_python.absolute()  # preserve virtual-environment entry points
    if not plot_python.is_file():
        cli.error(f"Missing plot interpreter: {plot_python}")
    checksums = {path: digest for digest, path in
                 (line.split("  ", 1) for line in (ROOT / "SHA256SUMS").read_text().splitlines())}
    verify(ROOT / "input-manifest.json", checksums["input-manifest.json"])
    verify(ROOT / "environment-lock.json", checksums["environment-lock.json"])
    for filename, expected in manifest["programs"].items():
        verify(ROOT / filename, expected)
    for case in selected:
        for filename, expected in cases[case].items():
            verify(ROOT / case / filename, expected)
    lock = json.loads((ROOT / "environment-lock.json").read_text())
    binary_sha = check_executable(binary, lock["rucpd"]["sha256"], cases, checksums)
    out.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, MPLBACKEND="Agg", PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1")
    env.setdefault("MPLCONFIGDIR", str(out / ".matplotlib"))
    logs = out / "logs"
    logs.mkdir()
    receipt = {"status":"RUNNING", "rucpd_sha256":binary_sha, "selected":selected, "verified":{}}
    def save():
        (out / "run.json").write_text(json.dumps(receipt, indent=2) + "\n")

    save()
    try:
        triangles = out / "models/triangle"
        if any(c.startswith("models/triangle/") for c in selected):
            # The generator only writes vertex and edge lists. Compare each used graph with its release copy.
            generated = out / ".generated-triangles"
            generated.mkdir()
            with (logs / "triangle-generator.log").open("wb") as log:
                subprocess.run([sys.executable, str(PROGRAMS / "make_model.py")],
                               cwd=generated, env=env, check=True, stdout=log, stderr=log)
        for case in selected:
            print(f"Computing {case}", flush=True)
            dest = out / case
            for filename, expected in cases[case].items():
                source = ROOT / case / filename
                if dest.parent == triangles:
                    source = generated / dest.name / filename
                target = dest / filename
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(source, target)
                verify(target, expected)
            with (logs / (case.replace("/", "-") + ".log")).open("wb") as log:
                products = calculate(case, dest, binary, plot_python, env, log)
            for filename in products:
                verify(dest / filename, checksums[case + "/" + filename])
            receipt["verified"][case] = products
            save()
        verify(binary, binary_sha)
        receipt["status"] = "PASS"
    except BaseException as error:
        receipt.update(status="FAILED", error=str(error))
        raise
    finally:
        save()
    print(f"PASS: {len(selected)} cases. Results: {out}")


if __name__ == "__main__":
    main()
