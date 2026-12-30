# Adds the constructors for a retrieval grid that is a subset of the forward
# model grid to StateMappingBasisMatrix from swig

import numpy as np

from refractor.framework_swig.state_mapping_basis_matrix import StateMappingBasisMatrix


def _make_maps(cls, x, ind, log_interp=True):
    """Return the interpolation matrix from the retrieval grid to the full
    grid and its inverse, as (m_state, m_pars). Both are the transpose of what
    StateMappingBasisMatrix takes, so m_state is (retrieval, full) and m_pars
    is (full, retrieval).

    x is the full grid, increasing or decreasing. ind are the indexes of the
    retrieval grid in it, in increasing order and counted from 1; those past
    the end of x are left out. The interpolation is linear in log(x), or in x
    if log_interp is False. Full grid points outside of the retrieval grid
    get 0. This is make_maps of muses-py."""
    x = np.asarray(x, dtype=np.float64)
    if log_interp:
        x = np.log(x)
    if x[1] < x[0]:
        x = -x
    ind = np.asarray(ind)
    ind = ind[ind <= len(x)]
    if len(ind) < 2:
        raise ValueError(f"The retrieval grid needs at least 2 points, not {len(ind)}")
    if ind.min() < 1:
        raise ValueError("The first point of the full grid has index 1")
    ret_x = x[ind - 1]
    if not np.all(np.diff(ret_x) > 0):
        raise ValueError("The retrieval grid needs to be in the order of the full grid, without duplicates")
    m_state = np.zeros((len(ind), len(x)))
    for j, (x1, x2) in enumerate(zip(ret_x[:-1], ret_x[1:], strict=True)):
        k = (x >= x1) & (x <= x2)
        coef = (x2 - x[k]) / (x2 - x1)
        m_state[j, k] = coef
        m_state[j + 1, k] = 1.0 - coef
    m_pars = m_state.T @ np.linalg.inv(m_state @ m_state.T)
    return m_state, m_pars


def _from_x_subset(cls, x, ind, log_interp=True):
    """Mapping for a retrieval grid that is the subset ind (counted from 0) of
    the full grid x, e.g. the pressure levels. The full grid values are
    interpolated linearly in log(x), or in x (e.g. for a wavelength) if
    log_interp is False."""
    m_state, m_pars = cls.make_maps(x, np.asarray(ind) + 1, log_interp)
    return cls(m_state.transpose(), m_pars.transpose())


def _from_x_subset_exclude_gap(cls, x, ind, log_interp=True, gap_threshold=50.0):
    """Like from_x_subset, but nothing is interpolated between two neighboring
    retrieval points further than gap_threshold apart: the full grid points
    between them get 0, so a retrieval leaves them as they are. The threshold
    is in the units of x, also if log_interp is True. x needs to be
    increasing."""
    x = np.asarray(x, dtype=np.float64)
    ind = np.asarray(ind)
    if not np.all(np.diff(x) > 0):
        raise ValueError("x needs to be increasing")
    m_state, m_pars = cls.make_maps(x, ind + 1, log_interp)
    x_ret = x[ind]
    for x1, x2 in zip(x_ret[:-1], x_ret[1:], strict=True):
        if x2 - x1 > gap_threshold:
            m_state[:, (x > x1) & (x < x2)] = 0
    return cls(m_state.transpose(), m_pars.transpose())


StateMappingBasisMatrix.make_maps = classmethod(_make_maps)
StateMappingBasisMatrix.from_x_subset = classmethod(_from_x_subset)
StateMappingBasisMatrix.from_x_subset_exclude_gap = classmethod(_from_x_subset_exclude_gap)

__all__ = []
