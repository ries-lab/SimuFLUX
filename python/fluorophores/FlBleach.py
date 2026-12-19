import numpy as np

from .Fluorophore import Fluorophore

class FlBleach(Fluorophore):
    def __init__(self, pos=[0,0,0], brightness=1000):
        super().__init__(pos, brightness)
        self._photonbudget = np.inf

    def intensity(self, I0, dwelltime, time, phfac):
        remainingphotons = self.remainingphotons
        if remainingphotons <= 0:
            return 0
        intensity = self.brightness*I0*dwelltime
        
        # intensity is detected (includes the pinhole factor phfac), the
        # budget counts emitted photons: compare like with like, so the
        # remaining budget can never go negative. fmin ignores NaN
        # (inf*0 when phfac == 0), as MATLAB's min does.
        with np.errstate(invalid='ignore'):
            Io = np.fmin(intensity, remainingphotons*phfac)
        if np.all(phfac == 0):
            self.remainingphotons = remainingphotons
        else:
            self.remainingphotons = remainingphotons - Io/phfac

        return Io
    
    @property
    def photonbudget(self):
        return self._photonbudget
    
    @photonbudget.setter
    def photonbudget(self, val):
        self._photonbudget = val
        self.reset(0)

    def reset(self, time=None):
        # resets the counter for bleaching, i.e. switches the fluorophore on again
        self.remainingphotons = np.random.exponential(self.photonbudget)
