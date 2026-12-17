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


def _sqrtm_batch(a):
    """Matrix square root of an array of square matrices, via eigh.

    Matches POT's ``NumpyBackend.sqrtm`` (used inside ``dist_bures_squared``
    and ``bures_barycenter_fixpoint``), extended to leading batch dimensions:
    ``a`` may be ``(..., d, d)`` and the result has the same shape.
    """
    L, V = np.linalg.eigh(a)
    L = np.sqrt(L)
    Q = np.einsum("...jk,...k->...jk", V, L)
    return np.einsum("...jk,...kl->...jl", Q, np.swapaxes(V, -1, -2))


def _batched_bures_squared(m_s, m_t, C_s, C_t):
    """Squared Bures distances between the components of two GMMs, for a batch.

    Mirrors ``ot.gmm.dist_bures_squared`` (uses the same eigh-based matrix
    square root), but broadcast over a leading point dimension: ``m_s`` is
    ``(P, k_s, d)``, ``m_t`` ``(P, k_t, d)``, ``C_s`` ``(P, k_s, d, d)``,
    ``C_t`` ``(P, k_t, d, d)``; returns ``(P, k_s, k_t)``. Setting ``P = 1``
    reproduces ``dist_bures_squared`` exactly (verified to 1e-15).
    """
    Dm = np.sum((m_s[:, :, None, :] - m_t[:, None, :, :]) ** 2, axis=-1)
    Cs12 = _sqrtm_batch(C_s)
    C2 = np.einsum("pikl,pjlm,pimn->pijkn", Cs12, C_t, Cs12)
    C = _sqrtm_batch(C2)
    trCs = np.einsum("pikk->pi", C_s)[:, :, None]
    trCt = np.einsum("pjkk->pj", C_t)[:, None, :]
    trC = np.einsum("pijaa->pij", C)
    return np.maximum(Dm + trCs + trCt - 2.0 * trC, 0.0)


def batched_gmm_barycenter(m_s, C_s, w_s, m_init, C_init, w_bar, weights,
                           iterations=100):
    """GMM-OT barycenters of a batch of per-point GMMs, in one Python call.

    Computes the fixed-point barycenter (POT's
    ``ot.gmm.gmm_barycenter_fixed_point``, euclidean projection) for every
    point of a bundle at once, mirroring how ``batched_gmm_ot_loss`` batches
    the pointwise distance. Each of the ``P`` points is the GMM-OT barycenter
    of the same ``S`` streamlines' per-point GMMs at that arc-length position.

    Parameters
    ----------
    m_s : (S, P, k, d) component means of the S streamlines at every point
    C_s : (S, P, k, d, d) component covariances
    w_s : (S, P, k) component weights
    m_init : (P, k, d) barycenter means, initialised from the reference GMM
    C_init : (P, k, d, d) barycenter covariances, initialised from the reference
    w_bar : (P, k) barycenter weights (fixed, not optimized)
    weights : (S,) barycenter coefficients (uniform over the streamlines)
    iterations : int
        Number of fixed-point rounds (POT's default is 100).

    Returns
    -------
    (means, covs) : ((P, k, d), (P, k, d, d)) arrays.

    The batch is bit-for-bit invariant to how the P points are split across
    calls (the per-round work and the inner Bures fixed point are computed
    independently per point and per component), so distributing the points
    over a mizu pool reproduces the sequential result exactly. The per-point
    solves match ``gmm_barycenter_fixed_point`` up to the convergence
    tolerance of the inner Bures fixed point.
    """
    m_s = np.ascontiguousarray(m_s, dtype=np.float64)
    C_s = np.ascontiguousarray(C_s, dtype=np.float64)
    w_s = np.ascontiguousarray(w_s, dtype=np.float64)
    m_init = np.ascontiguousarray(m_init, dtype=np.float64)
    C_init = np.ascontiguousarray(C_init, dtype=np.float64)
    w_bar = np.ascontiguousarray(w_bar, dtype=np.float64)
    weights = np.ascontiguousarray(weights, dtype=np.float64)
    S, P, k_src, d = m_s.shape
    # The barycenter keeps the reference's component count k_ref, while a
    # source GMM may have its own (POT solves the (k_ref, k_src) transport
    # plan directly); the R side zero-pads sources to a common k_src.
    k_ref = w_bar.shape[1]

    means = m_init.copy()
    covs = C_init.copy()
    for _ in range(int(iterations)):
        # plans: (P, S, k_ref, k_src) transport plans of every (point,
        # streamline) pair
        pi = np.zeros((P, S, k_ref, k_src))
        for s in range(S):
            D = _batched_bures_squared(means, m_s[s], covs, C_s[s])
            for p in range(P):
                if _emd_c is not None:
                    G, cost, u, v, rc = _emd_c(
                        w_bar[p], w_s[s][p], D[p], 100000, 1)
                    pi[p, s] = G
                else:
                    pi[p, s] = emd2(w_bar[p], w_s[s][p], D[p])
        # euclidean barycentric projection (POT: means_selection /
        # covs_selection; the scale is the barycenter's component count k_ref,
        # exactly POT's n = means_init.shape[0])
        means_sel = np.zeros((P, k_ref, S, d))
        covs_sel = np.zeros((P, k_ref, S, d, d))
        for s in range(S):
            means_sel[:, :, s, :] = k_ref * np.einsum(
                "pij,pjd->pid", pi[:, s], m_s[s])
            covs_sel[:, :, s, :, :] = k_ref * np.einsum(
                "pij,pjab->piab", pi[:, s], C_s[s])
        # per-component Bures barycenter, batched over the (P, k_ref) slices
        # and iterated until every slice converges (like bures_barycenter_fixpoint)
        sel = covs_sel.reshape(P * k_ref, S, d, d)
        Cb = np.sum(sel * weights[None, :, None, None], axis=1)
        for _ in range(1000):
            Cb12 = _sqrtm_batch(Cb)
            inner = np.matmul(np.matmul(Cb12[:, None, :, :], sel),
                              Cb12[:, None, :, :])
            Cnew = np.sum(
                _sqrtm_batch(inner) * weights[None, :, None, None], axis=1)
            diffs = np.linalg.norm(Cb - Cnew, axis=(-2, -1))
            if np.all(diffs <= 1e-7):
                break
            Cb = Cnew
        covs = Cb.reshape(P, k_ref, d, d)
        means = np.sum(means_sel * weights[None, None, :, None], axis=2)
    return means, covs
