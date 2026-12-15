"""Split the test files into balanced shards for the CI job (.github/workflows/tests.yml).

Uses the measured run time per file in tests/test_times.json (seconds; files not
listed count as 10 s) and assigns files greedily, longest first, to the shard with
the least total time. Prints the files of one shard, separated by spaces.

    python tools/test_shards.py --shard 0 --of 4
"""

import argparse
import json
import pathlib

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
TIMES_FILE = REPO_ROOT / "tests" / "test_times.json"
DEFAULT_SECONDS = 10.0


def shards(files, times, count):
    buckets = [[0.0, []] for _ in range(count)]
    for name in sorted(files, key=lambda f: (-times.get(f, DEFAULT_SECONDS), f)):
        bucket = min(buckets, key=lambda b: b[0])
        bucket[0] += times.get(name, DEFAULT_SECONDS)
        bucket[1].append(name)
    return [sorted(b[1]) for b in buckets]


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--shard", type=int, required=True)
    parser.add_argument("--of", type=int, required=True)
    args = parser.parse_args(argv)
    files = sorted(str(p.relative_to(REPO_ROOT)) for p in (REPO_ROOT / "tests").glob("test_*.py"))
    times = json.loads(TIMES_FILE.read_text()) if TIMES_FILE.is_file() else {}
    print(" ".join(shards(files, times, args.of)[args.shard]))


if __name__ == "__main__":
    main()
