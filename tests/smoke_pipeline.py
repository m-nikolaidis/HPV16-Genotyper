"""End-to-end test of the genotyping pipeline on the bundled example data.

Usage:
    python -m tests.smoke_pipeline [--bin-dir DIR] [--output DIR]
    python -m tests.smoke_pipeline --update-expected

Runs the full pipeline (HPV16 filter, gene identification, lineage and
cancer SNPs, annotation, MUSCLE alignments, FastME trees) with real external
tools on hpv16genotyper/misc/exampleData.fa, which holds three HPV16 genomes
and one HPV35 genome that must be filtered out. The result tables are compared
with the reference copies in tests/expected/exampleData/, and every tree
must have exactly the same relationships (unrooted topology) as its reference.

--bin-dir puts DIR first on PATH so the run uses exactly those executables
(for example the Windows tools bundled into the app). The output of the run is
kept in --output (default: test-output/exampleData, replaced on every run).
"""
import argparse
import os
import pathlib
import shutil
import sys

import pandas as pd
from Bio import Phylo, SeqIO

from hpv16genotyper import appFunctions

PROJECT_ROOT = pathlib.Path(__file__).resolve().parents[1]
EXAMPLE_DATA = PROJECT_ROOT / "hpv16genotyper" / "misc" / "exampleData.fa"
EXPECTED_DIR = PROJECT_ROOT / "tests" / "expected" / "exampleData"
DEFAULT_OUTPUT = PROJECT_ROOT / "test-output" / "exampleData"

HPV16_GENOMES = {"MT316214.1", "EU_MT783410", "KU684312.1"}
NON_HPV16_GENOMES = {"HPV35_X74477"}
GENES = {"E1", "E2", "E4", "E5", "E6", "E7", "L1", "L2"}
TABLES = (
    "GeneIdentification_results",
    "LineageSpecificSNPs",
    "cancerSNP_results",
)
TEXT_FILES = ("nonHPV16.txt", "putativeRecombinants.txt")


def run_example(output: pathlib.Path, bin_dir: pathlib.Path = None) -> pathlib.Path:
    """Run the pipeline on the example data; return the results directory."""
    if bin_dir is not None:
        os.environ["PATH"] = f"{bin_dir.resolve()}{os.pathsep}{os.environ['PATH']}"
    output = output.resolve()
    if output.exists():
        shutil.rmtree(output)
    # main() checks write permission on the parent, so it must exist.
    output.parent.mkdir(parents=True, exist_ok=True)

    params = appFunctions._defaultparams()
    params["in"] = str(EXAMPLE_DATA.parent)
    params["query"] = EXAMPLE_DATA.name
    params["out"] = output
    params["num_threads"] = 2
    paramsdf = pd.DataFrame.from_dict(params, orient="index", columns=["Value"])

    result = appFunctions.MainFunctions().main(paramsdf)
    if result is None:
        raise AssertionError("Pipeline refused the input (see checks in main)")
    _, outdir, hpv16error = result
    if hpv16error:
        raise AssertionError("Pipeline found no HPV16 sequences")
    return pathlib.Path(outdir)


def _read_table(path: pathlib.Path) -> pd.DataFrame:
    if path.suffix == ".xlsx":
        table = pd.read_excel(path, engine="openpyxl")
    else:
        table = pd.read_csv(path)
    # Row order is not part of the contract; sort on a text copy of the table.
    order = table.astype(str).sort_values(list(table.columns)).index
    return table.loc[order].reset_index(drop=True)


def _lines(path: pathlib.Path) -> set:
    return {line.strip() for line in path.read_text().splitlines() if line.strip()}


def tree_splits(tree_path: pathlib.Path):
    """Return (leaf names, splits) describing a tree's unrooted topology.

    Every internal branch splits the leaves in two; a split is stored as the
    side without the alphabetically first leaf. Two trees have exactly the same
    relationships when their leaf sets and split sets are equal, whatever the
    branch lengths, the root position or the order of children.
    """
    tree = Phylo.read(tree_path, "newick")
    names = [leaf.name for leaf in tree.get_terminals()]
    leaves = frozenset(names)
    if len(leaves) != len(names):
        raise AssertionError(f"{tree_path.name} has duplicate leaf names")
    anchor = min(leaves)
    splits = set()
    for clade in tree.find_clades():
        if clade is tree.root or clade.is_terminal():
            continue
        side = frozenset(leaf.name for leaf in clade.get_terminals())
        if anchor in side:
            side = leaves - side
        if 1 < len(side) < len(leaves) - 1:  # skip trivial splits
            splits.add(side)
    return leaves, splits


def _describe_split(split, leaves) -> str:
    small = split if len(split) <= len(leaves) / 2 else leaves - split
    return "{" + ", ".join(sorted(small)) + "}"


def compare_trees(actual: pathlib.Path, expected: pathlib.Path) -> list:
    """Return the differences in relationships between two trees."""
    actual_leaves, actual_splits = tree_splits(actual)
    expected_leaves, expected_splits = tree_splits(expected)
    if actual_leaves != expected_leaves:
        return [
            f"{actual.name}: leaves differ, missing "
            f"{sorted(expected_leaves - actual_leaves)}, unexpected "
            f"{sorted(actual_leaves - expected_leaves)}"
        ]
    differences = []
    for split in sorted(expected_splits - actual_splits, key=sorted):
        differences.append(
            f"{actual.name}: missing clade {_describe_split(split, actual_leaves)}"
        )
    for split in sorted(actual_splits - expected_splits, key=sorted):
        differences.append(
            f"{actual.name}: unexpected clade {_describe_split(split, actual_leaves)}"
        )
    return differences


def check_outputs(outdir: pathlib.Path) -> None:
    """Raise AssertionError if the run's output is missing or wrong."""
    problems = []

    def expect(condition, message):
        if not condition:
            problems.append(message)

    expect((outdir / "logfile.log").is_file(), "logfile.log is missing")
    expect(
        _lines(outdir / "nonHPV16.txt") == NON_HPV16_GENOMES,
        f"nonHPV16.txt should list exactly {sorted(NON_HPV16_GENOMES)}",
    )
    filtered = {r.id for r in SeqIO.parse(outdir / "Filtered_exampleData.fa", "fasta")}
    expect(
        filtered == HPV16_GENOMES,
        f"Filtered_exampleData.fa has {sorted(filtered)}, "
        f"expected {sorted(HPV16_GENOMES)}",
    )

    for name in TABLES:
        actual = outdir / f"{name}.xlsx"
        if not actual.is_file():
            problems.append(f"{actual.name} is missing")
            continue
        try:
            pd.testing.assert_frame_equal(
                _read_table(actual),
                _read_table(EXPECTED_DIR / f"{name}.csv"),
                check_dtype=False,
                check_exact=False,
                rtol=1e-6,
            )
        except AssertionError as error:
            problems.append(f"{actual.name} differs from the reference:\n{error}")
    for name in TEXT_FILES:
        expect(
            _lines(outdir / name) == _lines(EXPECTED_DIR / name),
            f"{name} differs from the reference",
        )

    # One alignment and one tree per gene per HPV16 genome. Alignments are not
    # compared byte for byte (MUSCLE builds differ between platforms), but each
    # tree must have exactly the reference tree's relationships.
    expected_stems = {f"{genome}_{gene}_aln" for genome in HPV16_GENOMES for gene in GENES}
    alignments = {p.stem for p in (outdir / "Alignments").glob("*_aln.fa")}
    expect(
        alignments == expected_stems,
        f"alignments: missing {sorted(expected_stems - alignments)}, "
        f"unexpected {sorted(alignments - expected_stems)}",
    )
    for stem in sorted(expected_stems):
        tree_path = outdir / "Phylogenetic_Trees" / f"{stem}_NJ_tree.nwk"
        if not tree_path.is_file() or tree_path.stat().st_size == 0:
            problems.append(f"{tree_path.name} is missing or empty")
            continue
        leaves, _ = tree_splits(tree_path)
        genome = stem.rsplit("_", 2)[0]
        expect(genome in leaves, f"{tree_path.name} does not contain {genome}")
        expect(len(leaves) > 2, f"{tree_path.name} has only {len(leaves)} leaves")
        problems.extend(
            compare_trees(tree_path, EXPECTED_DIR / "Phylogenetic_Trees" / tree_path.name)
        )

    if problems:
        raise AssertionError("\n".join(problems))


def update_expected(outdir: pathlib.Path) -> None:
    EXPECTED_DIR.mkdir(parents=True, exist_ok=True)
    for name in TABLES:
        table = pd.read_excel(outdir / f"{name}.xlsx", engine="openpyxl")
        table.to_csv(EXPECTED_DIR / f"{name}.csv", index=False)
    for name in TEXT_FILES:
        shutil.copyfile(outdir / name, EXPECTED_DIR / name)
    trees_dir = EXPECTED_DIR / "Phylogenetic_Trees"
    if trees_dir.exists():
        shutil.rmtree(trees_dir)
    shutil.copytree(outdir / "Phylogenetic_Trees", trees_dir)
    print(f"Reference output updated in {EXPECTED_DIR}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--bin-dir", type=pathlib.Path)
    parser.add_argument("--output", type=pathlib.Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--update-expected",
        action="store_true",
        help="store this run's tables as the new reference output",
    )
    args = parser.parse_args()

    outdir = run_example(args.output, args.bin_dir)
    print("Used executables:", *appFunctions._init_binaries(sys.platform), sep="\n  ")
    print(f"Output saved in {outdir}")
    if args.update_expected:
        update_expected(outdir)
    try:
        check_outputs(outdir)
    except AssertionError as error:
        print(f"End-to-end test FAILED:\n{error}", file=sys.stderr)
        return 1
    print("End-to-end test passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
