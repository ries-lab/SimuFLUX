import numpy as np

def est_donutLSQ1_2D(photonsi, patternpos, L, fwhm, background=0):
    maxrange = L
    photonsi = np.ravel(np.asarray(photonsi, dtype=float))
    photonsi = photonsi - background / len(photonsi)
    
    pi = photonsi / np.sum(photonsi)
    
    # Equation 2.63
    xest = -1 / (1 - (L**2 * np.log(2) / fwhm**2)) * np.sum(pi[:, None] * patternpos, axis=0)
    xest = np.minimum(xest, maxrange)
    
    return xest
