"""Re-run validation scenarios V1 to V6 and the joint-counting comparison, and write the results as tables.

Usage (from the root of the repository, after the main workflow has been run once):

    env -i HOME="$HOME" PATH=/usr/bin:/bin .venv/bin/python validation/run_recheck.py validation/results/<new folder>

What it needs
  - the environment and tools of the README (sections 4 and 5), and a finished main run (./smk --cores 4)
  - the two FASTQ files listed in validation/data_manifest.tsv, placed in data/validation/fastq/

What it writes
  - the tables listed at the end of this docstring, into the folder given as the argument (it must not exist yet)
  - working files in validation/work/ and reference files in resources/R64-1-1_chrI_validation and _coresN
    (the script stops if validation/work/ already exists, so that earlier results are never mixed in)
It does not touch config/, data/, results/ or the existing tables in validation/results/.

Scenarios (see docs/VALIDATION.md)
  V1  full run, 6 samples, empty output folder       V4  FASTQ pair of WT_REP1 replaced by its first 40,000 read pairs
  V2  run again with no change                       V5  option -B added to featureCounts
  V3  seventh sample added                           V6  full run on 1, 2, 4 and 8 cores, twice each
Joint counting: featureCounts is run once on the six BAM files of the main run and compared with the count matrix.

Tables
  runs.tsv                 planned and completed jobs and wall-clock time for V1 to V5
  job_counts.tsv           planned jobs per rule for V1 to V5
  V2.compare.tsv ...       per-file comparison before and after each of V2 to V5 (from validation/snapshot.py)
  checksums.tsv            SHA-256 of the count matrix and of the MultiQC general statistics table after each scenario
  V6_cores.tsv             the 8 runs of V6
  joint_vs_per_sample_counts.tsv   joint featureCounts run compared with the count matrix, per sample
"""

import csv
import gzip
import hashlib
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
WORK = Path("validation/work")
MAIN = WORK / "main" / "results"
REFERENCE = Path("resources/R64-1-1_chrI_validation")
BASE = ["--configfile", "validation/config.validation.yaml"]
SEVEN = ["--config", "samples=validation/samples.7.tsv"]
V5 = ["--configfile", "validation/config.validation.yaml", "validation/config.v5_featurecounts_B.yaml"]
PYTHON = sys.executable


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def sample_names(table):
    with open(table, newline="") as fh:
        return [row["sample"] for row in csv.DictReader(fh, delimiter="\t")]


def planned_jobs(text):
    """Jobs per rule from the 'Job stats' block of a dry run. Empty if nothing is to be done."""
    counts, inside = {}, False
    for line in text.splitlines():
        if line.startswith("Job stats:"):
            inside, counts = True, {}
            continue
        parts = line.split()
        if inside and len(parts) == 2 and parts[1].isdigit():
            if parts[0] == "total":
                assert sum(counts.values()) == int(parts[1]), "per-rule counts do not add up to the total"
                return counts
            counts[parts[0]] = int(parts[1])
    if "Nothing to be done" not in text:
        raise SystemExit("dry run: neither job statistics nor 'Nothing to be done' found")
    return {}


def smk(args, log_path):
    """Run ./smk with the given arguments. Returns (exit code, seconds, output)."""
    start = time.perf_counter()
    done = subprocess.run(["./smk", *args], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    seconds = time.perf_counter() - start
    Path(log_path).write_text(done.stdout)
    return done.returncode, seconds, done.stdout


def completed_jobs(output):
    found = re.findall(r"(\d+) of (\d+) steps \(100%\) done", output)
    return int(found[-1][0]) if found else 0


def write_table(path, header, rows):
    with open(path, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def scenario(name, cores, args, state):
    """Dry run, run, and record. Returns the per-rule plan."""
    code, _seconds, text = smk(["-n", "--cores", str(cores), *args], WORK / "raw" / f"{name}.dryrun.txt")
    if code != 0:
        raise SystemExit(f"{name}: dry run failed, see {WORK}/raw/{name}.dryrun.txt")
    plan = planned_jobs(text)
    code, seconds, output = smk(["--cores", str(cores), *args], WORK / "raw" / f"{name}.run.log")
    done = completed_jobs(output)
    state["runs"].append((name, code, sum(plan.values()), done, f"{seconds:.1f}", cores))
    state["jobs"] += [(name, rule, n) for rule, n in sorted(plan.items())]
    print(f"{name}: exit {code}, planned {sum(plan.values())}, completed {done}, {seconds:.1f} s", flush=True)
    if code != 0:
        raise SystemExit(f"{name}: run failed, see {WORK}/raw/{name}.run.log")
    matrix = MAIN / "counts" / "count_matrix.tsv"
    stats = MAIN / "multiqc" / "multiqc_report_data" / "multiqc_general_stats.txt"
    shutil.copy(matrix, WORK / f"matrix_{name}.tsv")
    shutil.copy(stats, WORK / f"general_stats_{name}.txt")
    with open(matrix) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        genes = sum(1 for _ in fh)
    state["checksums"].append((name, sha256(matrix), genes, len(header) - 1, sha256(stats)))
    return plan


def snapshot(name):
    path = WORK / f"snap_{name}.tsv"
    # results and logs of the validation run, and its reference files (the same set as in the first validation)
    subprocess.run([PYTHON, "validation/snapshot.py", "take", str(path), str(MAIN.parent), str(REFERENCE)], check=True,
                   stdout=subprocess.DEVNULL)
    return path


def compare(before, after, samples, detail):
    subprocess.run([PYTHON, "validation/snapshot.py", "compare", str(before), str(after), ",".join(samples), str(detail)],
                   check=True, stdout=subprocess.DEVNULL)


def first_read_pairs(path, pairs):
    """Replace a gzipped FASTQ file by its first `pairs` reads. The result is the same on every run (mtime 0)."""
    with gzip.open(path, "rb") as fh:
        data = b"".join(line for _i, line in zip(range(4 * pairs), fh))
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as out:
        out.write(data)


def joint_counting(out_dir):
    """featureCounts once on all BAM files of the main run, compared with the count matrix made from per-sample runs."""
    config = yaml.safe_load(open("config/config.yaml"))
    tools = yaml.safe_load(open("config/tools.macos.yaml"))["tools"]
    samples = sample_names(config["samples"])
    strand = {"none": "0", "forward": "1", "reverse": "2"}[config["strandedness"]]
    fc = config["featurecounts"]
    gtf = f"resources/{config['reference']['name']}/annotation/genes.validated.gtf"
    bams = [f"{config['outdir']}/align/{s}.bam" for s in samples]
    work = WORK / "joint"
    work.mkdir(parents=True)
    joint = work / "joint.featureCounts.txt"
    command = [tools["featurecounts"], "-T", str(config["threads"]), "-p", "--countReadPairs", "-s", strand,
               "-t", fc["feature_type"], "-g", fc["attribute"], *fc["extra"].split(), "-a", gtf, "-o", str(joint), *bams]
    done = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    (work / "featurecounts.log").write_text(done.stdout)
    if done.returncode != 0:
        raise SystemExit(f"joint featureCounts run failed, see {work}/featurecounts.log")

    with open(joint, newline="") as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if not r[0].startswith("#")]
    column = {name: i for i, name in enumerate(rows[0])}
    joint_counts = {s: {r[0]: int(r[column[b]]) for r in rows[1:]} for s, b in zip(samples, bams)}
    joint_genes = [r[0] for r in rows[1:]]
    with open(f"{config['outdir']}/counts/count_matrix.tsv", newline="") as fh:
        matrix = list(csv.reader(fh, delimiter="\t"))
    assert matrix[0][1:] == samples, "sample order of the count matrix differs from the sample table"
    matrix_genes = [r[0] for r in matrix[1:]]

    def summary(path):
        with open(path, newline="") as fh:
            table = list(csv.reader(fh, delimiter="\t"))
        return table[0][1:], {r[0]: [int(x) for x in r[1:]] for r in table[1:]}

    joint_columns, joint_summary = summary(str(joint) + ".summary")
    out = []
    for i, (s, bam) in enumerate(zip(samples, bams), start=1):
        merged = {r[0]: int(r[i]) for r in matrix[1:]}
        same = sum(1 for g in matrix_genes if joint_counts[s].get(g) == merged[g])
        _c, own = summary(f"{config['outdir']}/counts/featurecounts/{s}.featureCounts.txt.summary")
        k = joint_columns.index(bam)
        categories_same = sum(1 for status, values in joint_summary.items() if own.get(status) == [values[k]])
        out.append((s, len(matrix_genes), same, len(matrix_genes) - same, sum(joint_counts[s].values()), sum(merged.values()),
                    f"{categories_same} of {len(joint_summary)}"))
    cells, same_cells = sum(r[1] for r in out), sum(r[2] for r in out)
    out.append(("all samples", f"{cells} cells", same_cells, cells - same_cells, sum(r[4] for r in out), sum(r[5] for r in out),
                "gene order identical" if joint_genes == matrix_genes else "GENE ORDER DIFFERS"))
    write_table(out_dir / "joint_vs_per_sample_counts.tsv",
                ["sample", "genes", "cells_identical", "cells_different", "total_joint_run", "total_count_matrix",
                 "summary_categories_identical"], out)
    print(f"joint counting: {same_cells} of {cells} cells identical", flush=True)


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    import os
    os.chdir(ROOT)
    out_dir = Path(sys.argv[1])
    if out_dir.exists():
        raise SystemExit(f"{out_dir} already exists. Give a new folder, so that earlier results are not overwritten.")
    if WORK.exists():
        raise SystemExit(f"{WORK} already exists. Remove it first (it only holds working files of an earlier validation run).")
    for folder in [REFERENCE] + [Path(f"resources/R64-1-1_chrI_cores{c}") for c in (1, 2, 4, 8)]:
        if folder.exists():
            raise SystemExit(f"{folder} already exists. Remove it first.")

    # the added sample must match the manifest
    with open("validation/data_manifest.tsv", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if not Path(row["path"]).exists() or sha256(row["path"]) != row["sha256"]:
                raise SystemExit(f"{row['path']} is missing or does not match validation/data_manifest.tsv")
    expected_matrix = Path("validation/expected.sha256").read_text().split()[0]

    out_dir.mkdir(parents=True)
    (WORK / "raw").mkdir(parents=True)
    (WORK / "data" / "fastq").mkdir(parents=True)
    for source in sorted(Path("data/test/fastq").glob("*.fastq.gz")) + sorted(Path("data/validation/fastq").glob("*.fastq.gz")):
        shutil.copy(source, WORK / "data" / "fastq" / source.name)

    six, seven = sample_names("validation/samples.6.tsv"), sample_names("validation/samples.7.tsv")
    state = {"runs": [], "jobs": [], "checksums": []}

    scenario("V1", 4, BASE, state)
    snap = {"V1": snapshot("V1")}
    scenario("V2", 4, BASE, state)
    snap["V2"] = snapshot("V2")
    compare(snap["V1"], snap["V2"], six, out_dir / "V2.compare.tsv")
    scenario("V3", 4, BASE + SEVEN, state)
    snap["V3"] = snapshot("V3")
    compare(snap["V2"], snap["V3"], seven, out_dir / "V3.compare.tsv")
    for read in ("1", "2"):
        first_read_pairs(WORK / "data" / "fastq" / f"SRR6357070_{read}.fastq.gz", 40000)
    scenario("V4", 4, BASE + SEVEN, state)
    snap["V4"] = snapshot("V4")
    compare(snap["V3"], snap["V4"], seven, out_dir / "V4.compare.tsv")
    scenario("V5", 4, V5 + SEVEN, state)
    snap["V5"] = snapshot("V5")
    compare(snap["V4"], snap["V5"], seven, out_dir / "V5.compare.tsv")

    write_table(out_dir / "runs.tsv", ["scenario", "exit", "planned_jobs", "executed_jobs", "elapsed_s", "cores"], state["runs"])
    write_table(out_dir / "job_counts.tsv", ["scenario", "rule", "planned_jobs"], state["jobs"])
    write_table(out_dir / "checksums.tsv",
                ["scenario", "count_matrix_sha256", "genes", "samples", "multiqc_general_stats_sha256"], state["checksums"])

    # V6: the same full run with a different number of cores, each time from empty output and reference folders
    rows = []
    for round_number in (1, 2):
        for cores in (1, 2, 4, 8):
            name = f"cores{cores}"
            shutil.rmtree(WORK / name, ignore_errors=True)
            shutil.rmtree(f"resources/R64-1-1_chrI_{name}", ignore_errors=True)
            (WORK / f"{name}.yaml").write_text(
                f"samples: config/samples.tsv\noutdir: {WORK}/{name}/results\nlogdir: {WORK}/{name}/logs\n"
                f"reference:\n  name: R64-1-1_chrI_{name}\n")
            args = ["--configfile", str(WORK / f"{name}.yaml")]
            tag = f"V6_{name}_round{round_number}"
            _code, _s, text = smk(["-n", "--cores", str(cores), *args], WORK / "raw" / f"{tag}.dryrun.txt")
            plan = sum(planned_jobs(text).values())
            code, seconds, output = smk(["--cores", str(cores), *args], WORK / "raw" / f"{tag}.run.log")
            matrix = WORK / name / "results" / "counts" / "count_matrix.tsv"
            same = "yes" if matrix.exists() and sha256(matrix) == expected_matrix else "no"
            rows.append((round_number, cores, code, plan, completed_jobs(output), f"{seconds:.1f}", same))
            print(f"V6 round {round_number}, {cores} cores: exit {code}, {completed_jobs(output)} jobs, {seconds:.1f} s, "
                  f"count matrix identical to the expected one: {same}", flush=True)
    write_table(out_dir / "V6_cores.tsv",
                ["round", "cores", "exit", "planned_jobs", "executed_jobs", "elapsed_s", "count_matrix_identical_to_expected"], rows)

    joint_counting(out_dir)
    print(f"tables written to {out_dir}")


if __name__ == "__main__":
    main()
