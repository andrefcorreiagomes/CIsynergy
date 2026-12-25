"""Examples: reproduces the graph of Figure 3 and the synergy values S^CI of Table 8 of arXiv:2403.16575v3.

Run with
    python -m cisynergy.examples
(the graph needs matplotlib, e.g. pip install ".[examples]"; table_8 runs without it).
"""

import dit
import numpy as np

from .cisynergy import cisynergy


def figure_3():
    """S^CI and S^d as functions of r = p(T = 0 | Y = (0, 0)) for the Adapted XOR distribution of Table 7."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        raise ImportError('figure_3 needs matplotlib: pip install matplotlib (or pip install ".[examples]")') from None
    rs = np.linspace(0, 1, 101)
    s_ci = []
    s_d = []
    for r in rs:
        # Outcomes (Y1, Y2, T), as in Table 7.
        d = dit.Distribution(['000', '001', '011', '101', '110'], [r / 4, (1 - r) / 4, 1 / 4, 1 / 4, 1 / 4])
        s_ci.append(cisynergy(d))
        # Y1 and Y2 have the same channel p(y_i | t) here, so I_cup^d(Y1, Y2 -> T) = I(Y2; T),
        # and the synergy of Kolchinsky (2022) is S^d = I(Y; T) - I(Y2; T).
        s_d.append(dit.shannon.mutual_information(d, [2], [0, 1]) - dit.shannon.mutual_information(d, [2], [1]))
    plt.plot(rs, s_ci)
    plt.plot(rs, s_d)
    plt.legend([r"$\mathregular{S^{CI}(Y_1, Y_2)}$", r"$\mathregular{S^{d}(Y_1, Y_2)}$"], loc="lower right")
    plt.xlabel("r")
    plt.ylabel("Synergy")
    plt.show()


# The distributions of Table 8. In each outcome, the target T is the last variable and the others are the sources.
TABLE_8 = {
    'XOR': dit.Distribution(['000', '011', '101', '110'], [0.25, 0.25, 0.25, 0.25]),
    'AND': dit.Distribution(['000', '010', '100', '111'], [0.25, 0.25, 0.25, 0.25]),
    'COPY': dit.Distribution(['000', '011', '102', '113'], [0.25, 0.25, 0.25, 0.25]),
    'RDNXOR': dit.uniform(['000', '011', '101', '110', '222', '233', '323', '332']),
    'RDNUNQXOR': dit.uniform(['000', '011', '101', '110', '022', '033', '123', '132', '204', '215', '305', '314', '226', '237',
                              '327', '336', '448', '459', '549', '558', '46a', '47b', '56b', '57a', '64c', '65d', '74d', '75c',
                              '66e', '67f', '76f', '77e']),
    'XORDUPLICATE': dit.uniform(['0000', '0111', '1001', '1110']),  # Y3 = Y2
    'ANDDUPLICATE': dit.uniform(['0000', '0110', '1000', '1111']),  # Y3 = Y2
    'XORLOSES': dit.uniform(['0000', '0111', '1011', '1100']),
    'XORMULTICOAL': dit.uniform(['0000', '1110', '2220', '3330', '2101', '3011', '0321', '1231']),
}


def table_8():
    """Print S^CI for the distributions of Table 8."""
    for name, d in TABLE_8.items():
        print(f'{name}: S^CI = {cisynergy(d):.3f}')


if __name__ == '__main__':
    table_8()
    figure_3()
