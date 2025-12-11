#!/usr/bin/env python3
import sys
from PIL import Image

if len(sys.argv) < 4:
    print("Usage: make_side_by_side.py <seq.png> <mpi.png> <output.png>")
    sys.exit(1)

seq = Image.open(sys.argv[1])
mpi = Image.open(sys.argv[2])

h = max(seq.height, mpi.height)
combined = Image.new("RGB", (seq.width + mpi.width, h))

combined.paste(seq, (0,0))
combined.paste(mpi, (seq.width,0))

combined.save(sys.argv[3])
print("Saved", sys.argv[3])
