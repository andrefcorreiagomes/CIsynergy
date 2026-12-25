r"""Union information I_\cup^{CI} and synergy S^{CI} of Gomes and Figueiredo, "A Measure of Synergy Based on Union Information".

The code follows the corrected definition of I_\cup^{CI} (arXiv:2403.16575v3). For sources A_1, ..., A_m, each a set of variables,
with A = A_1 u ... u A_m,

    I_\cup^{CI}(A_1, ..., A_m -> T) = min{ I(A;T), max_q I_q(A;T) },

where q ranges over the distributions q(t, y_A) = p(t) prod_{B in pi} p(y_B | t), for the partitions pi of the variables in A whose
blocks each lie inside some source. Synergy is S^{CI}(A_1, ..., A_m -> T) = I(Y;T) - I_\cup^{CI}(A_1, ..., A_m -> T), where Y is the
set of all the variables other than the target. Sources that are deterministic functions of other sources are not removed. A source that
is a subset of another source does not change the set of partitions, and hence does not change the result.

Variables are given by their position in each outcome of the distribution (0 for the first), or by their names if the distribution
has names (set with dit's Distribution.set_rv_names).

The helper functions _joint_array, _mutual_information, _partitions and _product_distribution, and the body of union_ci, are adapted
from dit (dit/pid/measures/ici.py, https://github.com/dit/dit), BSD 3-Clause License, Copyright (c) 2013, dit contributors; see
LICENSE-dit. We adapted them because we wanted this code to be dit friendly: it takes dit distributions as input and follows the
structure of dit's implementation of this measure (PID_CI), so that it runs easily with dit.
"""

import numpy as np

__all__ = ['union_ci', 'synergy_ci', 'cisynergy']


def _is_variable(v):
    """Whether `v` can name a single variable: a position (an integer, not a bool) or a name (a string)."""
    return isinstance(v, (int, np.integer, str)) and not isinstance(v, (bool, np.bool_))


def _positions(distribution, variables):
    """The positions of `variables` in the outcomes of `distribution`; each variable is a position or a name."""
    names = distribution.get_rv_names()
    try:
        variables = list(variables)
    except TypeError:
        raise TypeError(f'{variables!r} is not a list of variables: give positions (0 for the first variable) or names of the '
                        'distribution') from None
    positions = []
    for v in variables:
        if not _is_variable(v):
            raise TypeError(f'{v!r} is not a variable: give positions (0 for the first variable) or names of the distribution')
        if isinstance(v, (int, np.integer)):
            if not 0 <= v < distribution.outcome_length():
                raise ValueError(f'the distribution has no variable at position {v}')
            positions.append(int(v))
        elif names is not None and v in names:
            positions.append(names.index(v))
        else:
            raise ValueError(f'unknown variable {v!r}: give positions (0 for the first variable) or names of the distribution')
    return positions


def _target_positions(distribution, target):
    """The positions of the target's variables; the target is a single variable or a list of variables."""
    positions = _positions(distribution, [target] if _is_variable(target) else target)
    if not positions:
        raise ValueError('the target must have at least one variable')
    return positions


def _source_positions(distribution, sources):
    """The positions of the variables of each source; `sources` is a list of sources, each a list of variables."""
    if not _is_variable(sources):
        sources = list(sources)  # a generator would be used up by the check below
    if _is_variable(sources) or any(_is_variable(source) for source in sources):
        raise TypeError('sources must be a list of sources, each a list of variables, e.g. [[0], [1, 2]] or [[\'Y1\'], [\'Y2\', \'Y3\']]')
    return [_positions(distribution, source) for source in sources]


def _joint_array(distribution, variables, target):
    """The joint pmf of `variables` (one axis each) and `target` (last axis, all its variables together), as a dense array.

    `variables` and `target` are lists of positions in the outcomes of `distribution`.
    """
    if distribution.is_log():
        distribution = distribution.copy(base='linear')  # pmf holds log-probabilities otherwise
    groups = [[v] for v in variables] + [list(target)]
    keys = []
    for outcome, p in zip(distribution.outcomes, distribution.pmf):
        if p > 0:
            keys.append((tuple(tuple(outcome[i] for i in group) for group in groups), p))
    alphabets = [sorted({k[j] for k, _ in keys}, key=repr) for j in range(len(groups))]
    index = [{x: i for i, x in enumerate(alphabet)} for alphabet in alphabets]
    joint = np.zeros([len(alphabet) for alphabet in alphabets])
    for k, p in keys:
        joint[tuple(index[j][x] for j, x in enumerate(k))] += p
    return joint / joint.sum()


def _mutual_information(joint):
    """I(A;T) in bits, where T is the last axis of the joint pmf `joint` and A is all the other axes."""
    joint = joint.reshape(-1, joint.shape[-1])
    p_a = np.broadcast_to(joint.sum(axis=1, keepdims=True), joint.shape)
    p_t = np.broadcast_to(joint.sum(axis=0, keepdims=True), joint.shape)
    mask = joint > 0
    return float(np.sum(joint[mask] * (np.log2(joint[mask]) - np.log2(p_a[mask]) - np.log2(p_t[mask]))))


def _partitions(axes, source_axes):
    """The partitions of `axes` (a tuple of axes of the joint array) whose blocks each lie inside some source (a set of axes)."""
    if not axes:
        yield []
        return
    first, rest = axes[0], axes[1:]
    blocks = set()
    for source in source_axes:
        if first in source:
            pool = [a for a in rest if a in source]
            for mask in range(2 ** len(pool)):
                blocks.add((first,) + tuple(a for j, a in enumerate(pool) if mask >> j & 1))
    for block in sorted(blocks):
        remaining = tuple(a for a in rest if a not in block)
        for tail in _partitions(remaining, source_axes):
            yield [block] + tail


def _product_distribution(joint, partition, cache=None):
    """q(t, y_A) = p(t) prod_{B in partition} p(y_B | t), from the joint pmf `joint` (target on the last axis).

    `cache` is an optional dict, shared between calls on the same `joint`, that keeps p(t) and each p(y_B | t) once computed.
    """
    if cache is None:
        cache = {}
    n = joint.ndim - 1
    if 'p_t' not in cache:
        p_t = joint.sum(axis=tuple(range(n)), keepdims=True)
        cache['p_t'] = p_t
        cache['safe'] = np.where(p_t > 0, p_t, 1)
    q = cache['p_t'].copy()
    for block in partition:
        if block not in cache:
            others = tuple(i for i in range(n) if i not in block)
            cache[block] = joint.sum(axis=others, keepdims=True) / cache['safe']
        q = q * cache[block]
    return q


def union_ci(distribution, sources, target):
    r"""Compute the union information I_\cup^{CI}(A_1, ..., A_m -> T), in bits.

    Parameters
    ----------
    distribution : dit.Distribution
        The joint distribution.
    sources : list of lists
        The sources A_1, ..., A_m, each a list of variables, given by position (0 for the first variable of each outcome) or by name
        (e.g. [[0], [1, 2]], or [['Y1'], ['Y2', 'Y3']] if the distribution has names).
    target : variable or list
        The target T: a variable or a list of variables, by position or by name (e.g. 3, [3], 'T' or ['T']).

    Returns
    -------
    union : float
        I_\cup^{CI}(A_1, ..., A_m -> T).
    """
    source_positions = _source_positions(distribution, sources)
    target = _target_positions(distribution, target)
    source_variables = sorted({v for source in source_positions for v in source})
    if not source_variables:
        return 0.0
    if set(source_variables) & set(target):
        raise ValueError('the sources and the target must not share variables')
    joint = _joint_array(distribution, source_variables, target)
    source_axes = [set(source_variables.index(v) for v in source) for source in source_positions]
    mi_all = _mutual_information(joint)
    cache = {}  # p(t) and the p(y_B | t), computed once for all the partitions
    max_iq = max(_mutual_information(_product_distribution(joint, partition, cache))
                 for partition in _partitions(tuple(range(len(source_variables))), source_axes))
    return min(mi_all, max_iq)


def synergy_ci(distribution, sources, target, all_variables=None):
    r"""Compute the synergy S^{CI}(A_1, ..., A_m -> T) = I(Y;T) - I_\cup^{CI}(A_1, ..., A_m -> T), in bits.

    Parameters
    ----------
    distribution : dit.Distribution
        The joint distribution.
    sources : list of lists
        The sources A_1, ..., A_m, each a list of variables, given by position (0 for the first variable of each outcome) or by name.
    target : variable or list
        The target T: a variable or a list of variables, by position or by name.
    all_variables : list, optional
        The variables of Y, whose information I(Y;T) is decomposed, by position or by name. They must include every variable of
        the sources and none of the target. By default, every variable of the distribution that is not in the target.

    Returns
    -------
    synergy : float
        S^{CI}(A_1, ..., A_m -> T).

    Notes
    -----
    As in Equation (7) of the article, the synergy is relative to I(Y;T), where Y is, by default, every variable that is not in
    the target. dit's synergy_ci (dit.pid.measures.ici) is relative to I(A;T), where A is the union of the sources; the two
    differ when some variable is in no source. To get dit's value, pass all_variables=the variables of the sources.
    """
    target = _target_positions(distribution, target)
    if all_variables is None:
        all_variables = [i for i in range(distribution.outcome_length()) if i not in target]
    else:
        all_variables = _positions(distribution, all_variables)
        if set(all_variables) & set(target):
            raise ValueError('all_variables must not include variables of the target')
        missing = {v for source in _source_positions(distribution, sources) for v in source} - set(all_variables)
        if missing:
            raise ValueError(f'all_variables must include every variable of the sources; missing positions: {sorted(missing)}')
    mi_all = _mutual_information(_joint_array(distribution, sorted(set(all_variables)), target))
    return mi_all - union_ci(distribution, sources, target)


def cisynergy(distribution, return_union_information=False):
    r"""Compute the synergy S^{CI} = I(Y;T) - I_\cup^{CI}(Y_1, ..., Y_n -> T), in bits, with the last variable as the target.

    The target T is the last variable of each outcome of the distribution, and every other variable is a single-variable source
    Y_i. For sources with several variables, use synergy_ci and union_ci.

    Parameters
    ----------
    distribution : dit.Distribution
        The joint distribution of (Y_1, ..., Y_n, T), with at least two variables.
    return_union_information : bool, optional
        If True, also return I_\cup^{CI}(Y_1, ..., Y_n -> T).

    Returns
    -------
    synergy : float, or list [synergy, union_information]
        S^{CI}; or [S^{CI}, I_\cup^{CI}(Y_1, ..., Y_n -> T)] if return_union_information is True.
    """
    n = distribution.outcome_length()
    if n < 2:
        raise ValueError('the distribution needs at least two variables: one or more sources and the target (the last variable)')
    sources = [[i] for i in range(n - 1)]
    union_information = union_ci(distribution, sources, [n - 1])
    synergy = _mutual_information(_joint_array(distribution, list(range(n - 1)), [n - 1])) - union_information
    if return_union_information:
        return [synergy, union_information]
    return synergy
