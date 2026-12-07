# Heating a disk on a Cartesian cut-cell grid

These Julia examples compare the numerical temperature with the analytical solution for a disk heated at its circular wall. The animations use a fixed temperature scale from 0 (initial temperature) to 1 (wall temperature).

## Stationary disk

[Open the notebook](examples/fixed_disk.ipynb) · [Open the GIF](animations/fixed_disk.gif)

![Heat diffusing inward from the wall of a stationary disk](animations/fixed_disk.gif)

## Hinged disk

The dot marks the hinge. The disk rotates through 40° and returns while heat continues to diffuse.

[Open the notebook](examples/moving_disk.ipynb) · [Open the GIF](animations/moving_disk.gif)

![Heated disk rotating about the fixed hinge and returning](animations/moving_disk.gif)
