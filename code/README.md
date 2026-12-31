# Code for "The optimal exponent in a separation inequality for random-cluster measures with cluster weight below two"

- `check.py` enumerates all configurations of small random graphs (at most seven vertices and eight edges) in
  floating point and prints the smallest gap found in each inequality that is tested. A gap below zero by more than
  rounding error would be a violation. The argument is the number of graphs.
- `check_order.py` tests, on the same kind of graphs, the ordering of two edge probabilities at z = 0 used in the
  proof of the rooted separation inequality. It reads `check.py` from the same folder.
- `figures.py` writes the figures to `../fig/` and prints the values behind two of them.

Run from this folder:

    python3 check.py 900 > check_out.txt
    python3 check_order.py > check_order_out.txt
    python3 figures.py

Random seeds are fixed. No input data is read and no network access is needed. The two checks use only the standard
library. The figures need Matplotlib. Tested with Python 3.9.6 and Matplotlib 3.9.4.

Paper: https://doi.org/10.5281/zenodo.25805504
