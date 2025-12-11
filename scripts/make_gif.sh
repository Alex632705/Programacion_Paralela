#!/bin/bash
mkdir -p results/animations

convert -delay 5 -loop 0 results/side_by_side/*.png results/animations/side_by_side.gif

echo "GIF generado en results/animations/side_by_side.gif"
