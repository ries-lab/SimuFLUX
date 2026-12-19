#Phase ramp.
#
# sys    System data
#
#
# E      Electric field [V/m]
# r      Radial position [Da/2]
# t      Incidence angle [rad]
# p      Polar angle [rad]
#

import numpy as np

from .math import pol2cart, cart2pol

def phaseramp(sys, E, r, t, p):
    xx, yy = pol2cart(p, r)
    xx = xx + sys['maskshift'][1]
    yy = yy + sys['maskshift'][0]
    p, r = cart2pol(xx, yy)
    
    e = np.exp(1j * p)
    # broadcast over the leading polarization axis (if any), so that the
    # modifier works at any position in sys['Ei'] (review P5)
    if np.ndim(E) == 1:
        # polarization vector (3,) from linear/circular applied first
        E = np.asarray(E)[:, None, None]
    E = E * e

    return E
