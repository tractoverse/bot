"""Batched squared GMM-OT losses for bot.

Implements the squared GMM-OT distance of Delon & Desolneux (2020) for P
arc-length points at once, in a single call from R. POT's `ot.gmm.gmm_ot_loss`
computes one point at a time and each R->Python round trip carries a large
fixed cost (reticulate bridge), so batching the P points into nested numpy
calls collapses P round trips into one.

The per-point result must match `ot.gmm.gmm_ot_loss` exactly: the squared
distance is the mean squared Euclidean distance between component means plus
the Bures distance term between their covariances, then solved as an optimal
transport problem between the two weight vectors w_s, w_t on the resulting
(k, k) cost matrix. The OT solve uses POT's low-level `emd_c()` C entry point
with the public `emd2()` as fallback (see below).
"""

import numpy as np
from ot.lp import emd2

# POT's public emd2() wraps the C network-simplex solver with a fair amount of
# Python-side housekeeping per call (backend dispatch, marginal checks,
# active-subset filtering, dual centering). On the small (k, k) problems bot
# generates this wrapper costs ~13x more than the solve itself, and because it
# runs under the GIL it is pure serialized cost. The low-level entry point
# emd_c() (ot.lp.emd_wrap) skips all of it and returns the cost as its second
# value. It is a private POT implementation detail, so try to import it and
# fall back to emd2() when it is unavailable.
try:
    from ot.lp.emd_wrap import emd_c as _emd_c
except ImportError:
    _emd_c = None


def batched_gmm_ot_loss(m_s, m_t, C_s, C_t, w_s, w_t):
    """Squared GMM-OT losses between P per-point GMMs, computed in one shot.

    Parameters
    ----------
    m_s, m_t : (P, k, d) component means of the two GMMs at each point
    C_s, C_t : (P, k, d, d) component covariances
    w_s, w_t : (P, k) component weights

    Returns
    -------
    (P,) numpy array of squared GMM-OT losses.

    Points with fewer than k components are zero-padded (weight 0 and zero
    covariance); zero-weight components contribute nothing to `emd2`. Inputs
    are copied to C-contiguous float64 arrays, both to satisfy numpy's linalg
    routines and so R's column-major arrays are handled regardless of memory
    layout.
    """
    m_s = np.ascontiguousarray(m_s, dtype=np.float64)
    m_t = np.ascontiguousarray(m_t, dtype=np.float64)
    C_s = np.ascontiguousarray(C_s, dtype=np.float64)
    C_t = np.ascontiguousarray(C_t, dtype=np.float64)
    w_s = np.ascontiguousarray(w_s, dtype=np.float64)
    w_t = np.ascontiguousarray(w_t, dtype=np.float64)
    P, k, d = m_s.shape

    # (P, k, k) squared Euclidean distance between component means
    Dm = np.sum((m_s[:, None, :, :] - m_t[:, :, None, :]) ** 2, axis=-1)

    # matrix square root of C_s via eigh: C^0.5 = U diag(sqrt(eps)) U^T
    es, Us = np.linalg.eigh(C_s)
    Us_scaled = Us * np.sqrt(np.maximum(es, 0))[:, :, None, :]
    Cs12 = np.einsum("pkab,pkcb->pkac", Us_scaled, Us)

    # C2[p, i, j] = Cs12[p, i] @ C_t[p, j] @ Cs12[p, i]  -> (P, k, k, d, d)
    C2 = np.einsum("pikl,pjlm,pimn->pijkn", Cs12, C_t, Cs12)
    ec, Uc = np.linalg.eigh(C2)
    Uc_scaled = Uc * np.sqrt(np.maximum(ec, 0))[:, :, :, None, :]
    C = np.einsum("pijab,pijcb->pijac", Uc_scaled, Uc)

    trCs = np.einsum("pikk->pi", C_s)[:, :, None]   # (P, k, 1)
    trCt = np.einsum("pjkk->pj", C_t)[:, None, :]   # (P, 1, k)
    trC = np.einsum("pijaa->pij", C)                # (P, k, k)
    D = np.maximum(Dm + trCs + trCt - 2.0 * trC, 0.0)

    # The marginals are (k,) weight vectors and the cost matrices are
    # (k, k); a per-point call to the low-level emd_c() C solver runs the
    # network simplex directly, without the Python-side wrapper overhead of
    # emd2(). The emd2() path is the fallback used when emd_c is not
    # importable.
    out = np.empty(P)
    if _emd_c is not None:
        for p in range(P):
            G, cost, u, v, rc = _emd_c(w_s[p], w_t[p], D[p], 100000, 1)
            out[p] = cost
    else:
        for p in range(P):
            out[p] = emd2(w_s[p], w_t[p], D[p])

    return out
