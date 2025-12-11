#!/usr/bin/env python3
# scripts/stitch_frames.py
# usage: python3 stitch_frames.py <day> <out_png>
# Requires: Pillow (pip install pillow)

import sys, os
from PIL import Image

if len(sys.argv) < 3:
    print("Usage: stitch_frames.py <day> <out_png>")
    sys.exit(1)

day = int(sys.argv[1])
out = sys.argv[2]
tile_dir = "results/tiles"
tilemap_file = "results/tilemap.csv"

if not os.path.exists(tilemap_file):
    print("tilemap.csv not found. Run MPI once to generate tilemap.")
    sys.exit(1)

# Read tilemap
mapdata = {}
rows_total = 0
cols_total = 0
with open(tilemap_file, "r") as f:
    header = f.readline()
    for line in f:
        line=line.strip()
        if not line: continue
        rank,roff,coff,rows,cols = line.split(",")
        rank=int(rank); roff=int(roff); coff=int(coff); rows=int(rows); cols=int(cols)
        mapdata[rank] = (roff,coff,rows,cols)
        rows_total = max(rows_total, roff+rows)
        cols_total = max(cols_total, coff+cols)

# Create canvas of size GRID_SIZE x GRID_SIZE
GRID_SIZE = rows_total if rows_total>cols_total else cols_total
# But we know original grid is 1000 x 1000. Use actual extents:
IMG_W = cols_total
IMG_H = rows_total

canvas = Image.new('L', (IMG_W, IMG_H), color=0)

# Place each tile
for rank, info in mapdata.items():
    roff, coff, rows, cols = info
    tilename = os.path.join(tile_dir, f"day_{day:03d}_rank_{rank:04d}.pgm")
    if not os.path.exists(tilename):
        print("Missing tile:", tilename, " (skipping)")
        continue
    img = Image.open(tilename)
    # convert to L if needed
    img = img.convert('L')
    # paste at position (col_offset, row_offset)
    canvas.paste(img, (coff, roff))

# Save
os.makedirs(os.path.dirname(out), exist_ok=True)
canvas.save(out)
print("Saved stitched image:", out)
