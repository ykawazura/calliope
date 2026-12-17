"""Copy a verified paper input and its starting checkpoint into a new run directory."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

REPO = Path(__file__).resolve().parents[3]


def verify(path, expected):
    with path.open("rb") as data:
        actual = sha256(data.read()).hexdigest()
    if actual != expected:
        raise ValueError(f"SHA-256 does not match the paper input: {path}")


def stage(case, output, seed):
    if output.exists():
        raise FileExistsError(f"Run directory already exists: {output}")

    provenance = json.loads((case / "provenance.json").read_text())
    source = seed if seed is not None else REPO / provenance["initial_condition"]
    input_file = case / "calliope.in"
    verify(input_file, provenance["input_sha256"])
    ranks = int((case / "nproc").read_text())
    files = [line.split() for line in (case / "generated.sha256").read_text().splitlines()]

    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as scratch:
        prepared = Path(scratch) / "case"
        restart = prepared / "restart"
        restart.mkdir(parents=True)
        for expected, filename in files:
            shutil.copyfile(source / filename, restart / filename)
            verify(restart / filename, expected)
        for directory in ("out1d", "out2d", "out3d"):
            (prepared / directory).mkdir()
        shutil.copyfile(input_file, prepared / input_file.name)
        verify(prepared / input_file.name, provenance["input_sha256"])
        prepared.rename(output)
    return ranks


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, help="Case directory under Smooth_wave, OT2D or Turb3D")
    parser.add_argument("output", type=Path, help="New run directory")
    parser.add_argument("--seed", type=Path, help="Directory containing the archived starting .dat files")
    args = parser.parse_args()
    try:
        ranks = stage(args.case, args.output, args.seed)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")
    print(f"{args.output} (MPI ranks: {ranks})")


if __name__ == "__main__":
    main()
