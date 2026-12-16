import os
import pathlib
import shutil
import unittest

from tests import smoke_pipeline

TOOLS = ("makeblastdb", "blastn", "muscle", "fastme")


@unittest.skipUnless(
    all(shutil.which(tool) for tool in TOOLS),
    "external tools are not on PATH (run inside the pixi environment)",
)
class ExampleDataPipelineTests(unittest.TestCase):
    def test_example_data_runs_end_to_end_and_matches_reference(self):
        output = pathlib.Path(
            os.environ.get("HPV16_TEST_OUTPUT", smoke_pipeline.DEFAULT_OUTPUT)
        )
        outdir = smoke_pipeline.run_example(output)
        smoke_pipeline.check_outputs(outdir)


if __name__ == "__main__":
    unittest.main()
