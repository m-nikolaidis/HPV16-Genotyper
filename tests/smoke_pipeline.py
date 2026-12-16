"""End-to-end smoke test of the genotyping pipeline with real external tools.

Usage: python -m tests.smoke_pipeline [BIN_DIR]

BIN_DIR, when given, is put first on PATH so the run uses exactly those
executables (for example the Windows tools that get bundled into the app).
The reference genomes shipped with the app are used as the query, so every
stage (BLAST filter/gene ID/SNPs, MUSCLE alignments, FastME trees) runs.
"""
import os
import pathlib
import sys
import tempfile

import pandas as pd
from Bio import Phylo, SeqIO

from hpv16genotyper import appFunctions

SEQUENCES = (
    pathlib.Path(appFunctions.__file__).parent / "resources" / "sequences"
)


def main() -> int:
    if len(sys.argv) > 1:
        bin_dir = pathlib.Path(sys.argv[1]).resolve()
        os.environ["PATH"] = f"{bin_dir}{os.pathsep}{os.environ['PATH']}"

    binaries = appFunctions._init_binaries(sys.platform)
    print("Using executables:", *binaries, sep="\n  ")

    with tempfile.TemporaryDirectory() as tmp:
        tmp = pathlib.Path(tmp)
        query = tmp / "query.fa"
        records = list(
            SeqIO.parse(SEQUENCES / "Reference_genomes_profile_mafft_GINSI.fa", "fasta")
        )
        for record in records:
            record.seq = record.seq.replace("-", "")
        SeqIO.write(records, query, "fasta")

        params = appFunctions._defaultparams()
        params["in"] = str(tmp)
        params["query"] = query.name
        params["out"] = tmp / "results"
        params["num_threads"] = 2
        paramsdf = pd.DataFrame.from_dict(params, orient="index", columns=["Value"])

        result = appFunctions.MainFunctions().main(paramsdf)
        if result is None:
            print("Pipeline refused the input (see checks in main)", file=sys.stderr)
            return 1
        _, outdir, hpv16error = result
        if hpv16error:
            print("Pipeline found no HPV16 sequences", file=sys.stderr)
            return 1

        trees = sorted((outdir / "Phylogenetic_Trees").glob("*.nwk"))
        alignments = sorted((outdir / "Alignments").glob("*_aln.fa"))
        print(f"{len(alignments)} alignments, {len(trees)} trees")
        if not alignments or len(trees) != len(alignments):
            print("Expected one tree per alignment", file=sys.stderr)
            return 1
        for tree_path in trees:
            Phylo.read(tree_path, "newick")
    print("Smoke test passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
