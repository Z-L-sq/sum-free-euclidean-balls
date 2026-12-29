# Finite verification record

Local run with Python 3.10, Node.js 24 or GCC 13 as applicable. Commands are in the [README](README.md). These checks cover the programs and data indicated below.

## check_disk.py

```text
27 antipodal pairs. 138 forbidden selections. 346531 admissible subsets.
Eight weighted maxima: [38, 37, 264, 372, 102, 60, 58, 10]
Integrated cost: 1043 . Coefficient shortfall: 99499/546
Disk upper bound: 238429/479115 = 0.49764461559333356
All integer and fraction checks passed.
```

## check_sphere.py

```text
7 groups verified. Admissible 0/1 assignments: 942
Two angular configurations and parity inequalities verified.
S^3 comparison holds. Largest tested ratio at j = 12 (1.146767490).
S^4: 255 even degrees 2,...,510 verified.
Maximum at j=4: 12964422732846639781/27000000000000000000 (about 0.4801638049) < 481/1000.
Tail at all degrees j>=512: at most 0.4740040023 < 481/1000.
Contradiction at density 249/500: 1241/2500 < 249/500.
```
