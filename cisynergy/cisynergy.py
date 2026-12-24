r"""Union information I_\cup^{CI} and synergy S^{CI} of Gomes and Figueiredo, "A Measure of Synergy Based on Union Information".

The code follows the corrected definition of I_\cup^{CI} (arXiv:2403.16575v3). For sources A_1, ..., A_m, each a set of variables,
with A = A_1 u ... u A_m,

    I_\cup^{CI}(A_1, ..., A_m -> T) = min{ I(A;T), max_q I_q(A;T) },

where q ranges over the distributions q(t, a) = p(t) prod_{B in pi} p(a_B | t), for the partitions pi of the variables in A whose
blocks each lie inside some source. Synergy is S^{CI}(A_1, ..., A_m -> T) = I(Y;T) - I_\cup^{CI}(A_1, ..., A_m -> T), where Y is the
set of all the variables other than the target. Sources that are deterministic functions of other sources are not removed. A source that
is a subset of another source does not change the set of partitions, and hence does not change the result.
"""

import numpy as np

__all__ = ['union_ci', 'synergy_ci', 'cisynergy']


def _joint_array(d, variables, target):
    """The joint pmf of `variables` (one axis each) and `target` (last axis, all its variables together), as a dense array."""
    axes = [[v] for v in variables] + [list(target)]
    keys = []
    for outcome, p in zip(d.outcomes, d.pmf):
        if p > 0:
            keys.append((tuple(tuple(outcome[i] for i in ax) for ax in axes), p))
    alphabets = [sorted({k[j] for k, _ in keys}, key=repr) for j in range(len(axes))]
    index = [{x: i for i, x in enumerate(alpha)} for alpha in alphabets]
    arr = np.zeros([len(alpha) for alpha in alphabets])
    for k, p in keys:
        arr[tuple(index[j][x] for j, x in enumerate(k))] += p
    return arr / arr.sum()


def _mutual_information(arr):
    """I(A;T) in bits, where T is the last axis of `arr` and A is all the other axes."""
    joint = arr.reshape(-1, arr.shape[-1])
    p_a = np.broadcast_to(joint.sum(axis=1, keepdims=True), joint.shape)
    p_t = np.broadcast_to(joint.sum(axis=0, keepdims=True), joint.shape)
    mask = joint > 0
    return float(np.sum(joint[mask] * (np.log2(joint[mask]) - np.log2(p_a[mask]) - np.log2(p_t[mask]))))


def _partitions(variables, sources):
    """The partitions of `variables` (a tuple of axes) whose blocks each lie inside some source (a set of axes)."""
    if not variables:
        yield []
        return
    first, rest = variables[0], variables[1:]
    blocks = set()
    for src in sources:
        if first in src:
            pool = [v for v in rest if v in src]
            for mask in range(2 ** len(pool)):
                blocks.add((first,) + tuple(v for j, v in enumerate(pool) if mask >> j & 1))
    for block in sorted(blocks):
        remaining = tuple(v for v in rest if v not in block)
        for tail in _partitions(remaining, sources):
            yield [block] + tail


def _product_distribution(arr, partition):
    """q(a, t) = p(t) prod_{B in partition} p(a_B | t), from the joint array `arr` (target on the last axis)."""
    n = arr.ndim - 1
    p_t = arr.sum(axis=tuple(range(n)), keepdims=True)
    safe = np.where(p_t > 0, p_t, 1)
    q = p_t.copy()
    for block in partition:
        others = tuple(i for i in range(n) if i not in block)
        q = q * (arr.sum(axis=others, keepdims=True) / safe)
    return q


def union_ci(d, sources, target):
    r"""Compute the union information I_\cup^{CI}(A_1, ..., A_m -> T), in bits.

    Parameters
    ----------
    d : dit.Distribution
        The joint distribution.
    sources : list of lists
        The sources A_1, ..., A_m, each a list of variable indices of `d` (e.g. [[0], [1]] or [[0, 1], [1, 2]]).
    target : list
        The variable indices of the target T (e.g. [2]).

    Returns
    -------
    union : float
        I_\cup^{CI}(A_1, ..., A_m -> T).
    """
    variables = sorted({v for src in sources for v in src})
    if not variables:
        return 0.0
    if set(variables) & set(target):
        raise ValueError('the sources and the target must not share variables')
    arr = _joint_array(d, variables, target)
    axes = [set(variables.index(v) for v in src) for src in sources]
    whole = _mutual_information(arr)
    best = max(_mutual_information(_product_distribution(arr, part)) for part in _partitions(tuple(range(len(variables))), axes))
    return min(whole, best)


def synergy_ci(d, sources, target, whole=None):
    r"""Compute the synergy S^{CI}(A_1, ..., A_m -> T) = I(Y;T) - I_\cup^{CI}(A_1, ..., A_m -> T), in bits.

    Parameters
    ----------
    d : dit.Distribution
        The joint distribution.
    sources : list of lists
        The sources A_1, ..., A_m, each a list of variable indices of `d`.
    target : list
        The variable indices of the target T.
    whole : list, optional
        The variable indices of Y. By default, all the variables of `d` that are not in `target`.

    Returns
    -------
    synergy : float
        S^{CI}(A_1, ..., A_m -> T).
    """
    if whole is None:
        whole = [i for i in range(d.outcome_length()) if i not in target]
    return _mutual_information(_joint_array(d, sorted(whole), target)) - union_ci(d, sources, target)


def cisynergy(distribution, return_union_information=False):
    r"""This function receives a variable of type dit.Distribution and computes the synergy S = I(Y;T) - I_\cup^{CI}(Y_1, ..., Y_n -> T),
    where the sources Y_1, ..., Y_n are single variables. On the input distribution, the target T is assumed to be the last variable, and
    every other variable is a source. If return_union_information is True, this function returns [S, I_\cup^{CI}(Y_1, ..., Y_n -> T)];
    otherwise, it returns S. For sources with several variables, use synergy_ci and union_ci.
    """
    n = distribution.outcome_length()
    if n < 2:
        return None
    sources = [[i] for i in range(n - 1)]
    union_information = union_ci(distribution, sources, [n - 1])
    synergy = synergy_ci(distribution, sources, [n - 1])
    if return_union_information:
        return [synergy, union_information]
    return synergy
