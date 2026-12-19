import numpy as np

def est_GaussLSQ1_2D(photonsi, patternpos, L, sigma, iscenter=False, *args):
    photonsi = np.ravel(np.asarray(photonsi, dtype=float))
    pi = photonsi / np.sum(photonsi)
    Ls2 = L**2 / 8 / sigma**2
    # eq 2.63
    if iscenter:
        # centre point measured: correct for the extra (centre) term
        numrim = patternpos.shape[0] - 1
        xest = (numrim + np.exp(Ls2)) / Ls2 / numrim * np.sum(pi[:, None] * patternpos, axis=0)
    else:
        xest = np.sum(pi[:, None] * patternpos, axis=0) / Ls2

    return xest
