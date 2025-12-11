#!/usr/bin/env python3
# Convert sequential grid snapshot (txt) to PNG
import sys
from PIL import Image
import numpy as np

if len(sys.argv) < 3:
    print("Usage: sequential_to_png.py <grid.txt> <output.png>")
    sys.exit(1)

inp = sys.argv[1]
out = sys.argv[2]

data = np.loadtxt(inp, dtype=np.uint8)
h, w = data.shape

# Convert SIR state to grayscale:
# S=0 → black
# I=1 → 200
# R=2 → 120
# D=3 → 255
LUT = np.array([0,200,120,255], dtype=np.uint8)
img = LUT[data]

im = Image.fromarray(img, mode='L')
im.save(out)
print("Saved", out)
