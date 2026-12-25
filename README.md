# Implementation of $I_\cup^{CI}$ and $S^{CI}$

The two measures defined in "A Measure of Synergy Based on Union Information" - https://www.mdpi.com/1099-4300/26/3/271

The code follows the corrected definition of $I_\cup^{CI}$ in arXiv:2403.16575v3 (https://arxiv.org/abs/2403.16575), which no longer removes sources that are deterministic functions of other sources. For ANDDUPLICATE, this gives $S^{CI} = 0.130$ bits instead of the 0.270 bits of the originally published version.

# Contents

cisynergy.py contains the functions for the computation of both measures:

- `union_ci(distribution, sources, target)` and `synergy_ci(distribution, sources, target)` compute $I_\cup^{CI}$ and $S^{CI}$ for any number of sources, which may have several variables and may overlap;
- `cisynergy(distribution)` computes $S^{CI}$ (and, with `return_union_information=True`, also $I_\cup^{CI}$) when every variable but the last is a single-variable source and the last variable is the target.

Each source is a list of variables, and the target is a variable or a list of variables. A variable is given either by its position in each outcome of the `dit.Distribution` (0 for the first value of each outcome, 1 for the second, and so on) or, if the distribution has names, by its name. For example:

```python
import dit
from cisynergy import union_ci, synergy_ci

# ANDDUPLICATE: each outcome lists the values of (Y1, Y2, Y3, T), so Y1, Y2, Y3 and T
# are variables 0, 1, 2 and 3 of the distribution; here Y3 = Y2 and T = Y1 AND Y2.
dist = dit.Distribution(['0000', '0110', '1000', '1111'], [1/4] * 4)

print(union_ci(dist, sources=[[0], [1], [2]], target=[3]))    # I_cup(Y1, Y2, Y3 -> T) = 0.681
print(union_ci(dist, sources=[[0], [1, 2]], target=[3]))      # I_cup(Y1, (Y2, Y3) -> T) = 0.681
print(synergy_ci(dist, sources=[[0], [1], [2]], target=[3]))  # S^CI = 0.130 (Table 8)

# The same, with names instead of positions:
dist.set_rv_names(['Y1', 'Y2', 'Y3', 'T'])
print(union_ci(dist, sources=[['Y1'], ['Y2'], ['Y3']], target=['T']))    # 0.681
print(union_ci(dist, sources=[['Y1'], ['Y2', 'Y3']], target=['T']))      # 0.681
print(synergy_ci(dist, sources=[['Y1'], ['Y2'], ['Y3']], target=['T']))  # 0.130
```

`synergy_ci` follows Equation (7) of the article: the synergy is relative to $I(Y;T)$, where $Y$ is every variable that is not in the target (or the variables given in `all_variables`). dit's `synergy_ci` is relative to $I(A;T)$, where $A$ is the union of the sources; to get dit's value, pass `all_variables` equal to the variables of the sources.

dit also implements this measure, as `PID_CI`, with the full partial information decomposition. Up to version 2.4, dit follows the published definition, which removes sources that are deterministic functions of other sources: for the example above, it gives $I_\cup^{CI}(Y_1, Y_2, Y_3 \rightarrow T) = 0.541$ instead of 0.681.

`examples.py` reproduces the graph of Figure 3 and the synergy values of Table 8 of arXiv:2403.16575v3 (see Installation for how to run it).

# Credits

Some helper functions in cisynergy.py (`_joint_array`, `_mutual_information`, `_partitions` and `_product_distribution`), and the body of `union_ci`, are adapted from [dit](https://github.com/dit/dit) (`dit/pid/measures/ici.py`), under the BSD 3-Clause License, Copyright (c) 2013, dit contributors (see `LICENSE-dit`). We adapted them because we wanted this code to be dit friendly: it takes `dit.Distribution` objects as input and follows the structure of dit's implementation of this measure (`PID_CI`), so that it runs easily with dit.

# Requirements

Requires the [dit](https://github.com/dit/dit) library and numpy; the examples also need matplotlib.

# Installation

After setting your working directory to the folder that has the setup.py file, run
```
pip install .
```
or, to also install matplotlib for the examples,
```
pip install ".[examples]"
```
To run the examples (the graph of Figure 3 and the values of Table 8), run
```
python -m cisynergy.examples
```
