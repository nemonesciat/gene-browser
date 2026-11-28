"""Write a SYNTHETIC 23andMe-style raw file (not anyone's DNA) for demos and tests.

    python scripts/make_synthetic_genome.py examples/synthetic_23andme.txt
"""

import sys
from pathlib import Path

from genebrowser.demo import main

if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else "examples/synthetic_23andme.txt"))
