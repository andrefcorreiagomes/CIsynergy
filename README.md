# Implementation of $I_\cup^{CI}$ and $S^{CI}$

The two measures defined in "A Measure of Synergy Based on Union Information" - https://www.mdpi.com/1099-4300/26/3/271

The code follows the corrected definition of $I_\cup^{CI}$ in arXiv:2403.16575v3 (https://arxiv.org/abs/2403.16575), which no longer removes sources that are deterministic functions of other sources. For ANDDUPLICATE, this gives $S^{CI} = 0.130$ bits instead of the 0.270 bits of the originally published version.

# Contents

cisynergy.py contains the functions for the computation of both measures:

- `union_ci(d, sources, target)` and `synergy_ci(d, sources, target)` compute $I_\cup^{CI}$ and $S^{CI}$ for any number of sources, each a list of variable indices of the `dit.Distribution` `d`, so that sources may have several variables and may overlap;
- `cisynergy(d)` computes $S^{CI}$ (and, with `return_union_information=True`, also $I_\cup^{CI}$) when every variable but the last is a single-variable source and the last variable is the target.

For example, `union_ci(d, [[0], [1, 2]], [3])` computes $I_\cup^{CI}(Y_1, (Y_2, Y_3) \rightarrow T)$ for a distribution of $(Y_1, Y_2, Y_3, T)$.

\_\_\_init\_\_\_.py file contains some examples and reproduces the graph of Figure 3 and the synergy values of Table 8 of arXiv:2403.16575v3.

# Requirements

Requires the [dit](https://github.com/dit/dit) library.

# Instalation

After setting your working directory to the folder that has the setup.py file, simply run
```
pip install .
```
To execute the \_\_\_init\_\_\_.py file with the examples, run
```
import cisynergy
```
