#!/usr/bin/env python3
"""A0 for a recovery_driver built elsewhere (another compiler, or a machine without mpmath).

    python3 check_external.py write VECTORS                  the reference vectors (needs mpmath)
    python3 check_external.py check VECTORS OUT INJECT [NAME] the A0 criteria of test_recovery_fortran
                                                              on 'driver vectors VECTORS OUT' and
                                                              'driver inject INJECT'

Exit status 0 if every criterion holds, 1 otherwise.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_recovery_fortran as T  # noqa: E402


def main(argv):
    if len(argv) == 2 and argv[0] == 'write':
        T.R.write_vectors(argv[1], T.N_RANDOM)
        return 0
    if len(argv) in (4, 5) and argv[0] == 'check':
        name = argv[4] if len(argv) == 5 else 'external'
        ref, out = np.loadtxt(argv[1]), np.loadtxt(argv[2])
        worst, problems = T.compare_vectors(ref, out)
        problems += T.inject_problems(Path(argv[3]).read_text().splitlines())
        if worst:
            print(T.summary_line(name, worst, out))
        for p in problems:
            print('FAIL', p)
        print('[%s] %s' % (name, 'PASS' if not problems else 'FAIL (%d)' % len(problems)))
        return 0 if not problems else 1
    print(__doc__)
    return 2


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
