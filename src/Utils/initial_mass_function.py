"""Initial-mass functions used by Lux et Tenebrae analyses."""

from scipy.integrate import quad


def kroupa_imf_continuous(m):
    """Kroupa IMF for a mass in solar masses.

    Parameters:
    m (float): Mass in solar masses.

    Returns:
    float: IMF value for the given mass.
    """
    if m <= 0.08:
        return m**(-0.3)
    elif m < 0.5:
        return m**(-1.3)
    else:
        return m**(-2.3)


def kroupa_imf_normalization(m_min, m_max):
    """Integrate the adopted IMF between masses in solar masses."""
    normalization, _ = quad(kroupa_imf_continuous, m_min, m_max)
    return normalization