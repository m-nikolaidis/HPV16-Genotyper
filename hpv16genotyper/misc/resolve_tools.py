"""Print the external executables the application expects, one per line.

Used by the build workflow to decide what to bundle. It resolves the tools
through appFunctions._init_binaries, the same lookup the application itself
performs, so a package can never miss a tool the app will later ask for.

Exits non-zero, naming the missing tools, if any cannot be found.
"""
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))

from hpv16genotyper import appFunctions  # noqa: E402


def main() -> int:
    try:
        binaries = appFunctions._init_binaries(sys.platform)
    except FileNotFoundError as error:
        print(error, file=sys.stderr)
        return 1
    for path in binaries:
        print(path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
