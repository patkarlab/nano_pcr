"""Helper process for the thermodynamic check.

It is started by thermo.py with the same Python interpreter, reads a list of ordered sequence pairs
from standard input, and writes the free energy and melting temperature of the best duplex that
pairs the 3' end of the first sequence with the second. It imports nothing from nano_pcr, so it
does not matter how the main program was started. It is not meant to be run by hand.
"""
import pickle
import sys

import primer3


def main() -> int:
    conditions, pairs = pickle.load(sys.stdin.buffer)
    values = []
    for seq1, seq2 in pairs:
        result = primer3.calc_end_stability(seq1, seq2, **conditions)
        values.append((result.dg / 1000.0, result.tm) if result.structure_found else (0.0, 0.0))
    sys.stdout.buffer.write(pickle.dumps(values))
    return 0


if __name__ == "__main__":
    sys.exit(main())
