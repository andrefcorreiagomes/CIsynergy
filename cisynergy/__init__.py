"""Union information I_cup^CI and synergy S^CI of Gomes and Figueiredo (corrected version, arXiv:2403.16575v3).

The examples of the article (Figure 3 and Table 8) are in cisynergy/examples.py: run them with python -m cisynergy.examples.
"""

from .cisynergy import cisynergy, union_ci, synergy_ci

__all__ = ['union_ci', 'synergy_ci', 'cisynergy']
