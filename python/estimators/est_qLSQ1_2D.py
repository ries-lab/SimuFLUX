import numpy as np

def est_qLSQ1_2D(photonsi, patternpos):
    photonsi = np.ravel(np.asarray(photonsi, dtype=float))
    pi = photonsi / np.sum(photonsi)
    # eq 2.63; sum over the measurement points -> [x, y, z]
    xest = -np.sum(pi[:, None] * patternpos, axis=0)
    return xest
