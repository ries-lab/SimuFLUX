
# import time
import copy
import os
import pathlib
from dataclasses import dataclass

# import tensorflow as tf
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .psf import Psf
from .library import effField
from .library import effIntensity
from .library import conv2fft
from .library import convnfft

@dataclass
class PSFStruct:
    normalization : float = 1
    interp : callable = None

class Interpolator:
    """ Thin wrapper to support nearest neighbor interpolation only out of bounds.
    
    Mimics how we use griddedInterpolant(..., 'cubic', 'nearest') in the MATLAB
    version: query points inside the grid are interpolated with `method`,
    points outside the grid (per point, review P1) get the value of the
    nearest grid point. """
    def __init__(self, points, values, method='cubic'):
        self.inbounds_interp = RegularGridInterpolator(points, 
                                                       values, 
                                                       method = method, 
                                                       bounds_error = False,
                                                       fill_value = np.nan)
        self.outofbounds_interp = RegularGridInterpolator(points, 
                                                          values, 
                                                          method = 'nearest', 
                                                          bounds_error = False,
                                                          fill_value = None)
        grid = self.inbounds_interp.grid
        self._lower = np.array([np.min(g) for g in grid])
        self._upper = np.array([np.max(g) for g in grid])

    def __call__(self, xi):
        xi = np.asarray(xi, dtype=float)
        ndim = len(self._lower)
        pts = xi.reshape(-1, ndim)
        inbounds = np.all((pts >= self._lower) & (pts <= self._upper), axis=1)
        result = np.empty(pts.shape[0], dtype=np.result_type(self.values.dtype, float))
        if np.any(inbounds):
            result[inbounds] = self.inbounds_interp(pts[inbounds])
        if not np.all(inbounds):
            # out of bounds (or NaN), use nearest neighbor
            result[~inbounds] = self.outofbounds_interp(pts[~inbounds])
        return result.reshape(xi.shape[:-1])

    @property
    def method(self):
        return self.inbounds_interp.method
        
    @property
    def values(self):
        return self.inbounds_interp.values
    
    @property
    def grid(self):
        return self.inbounds_interp.grid
    

def _nonempty(Zr):
    return Zr is not None and np.size(Zr) > 0

def addzernikeaberrations(sys, addpar):
    # as MATLAB: only add the zernike modifier for a non-empty Zr (review P10)
    if _nonempty(sys.get('Zr')):
        sys['Ei'] = list(sys['Ei']) + ['zernike']
    elif _nonempty(addpar.get('Zr')):
        sys['Ei'] = list(sys['Ei']) + ['zernike']
        sys['Zr'] = addpar['Zr']
    return sys

def normpsf(psf):
    return psf, np.max(psf)

def range4PSF(psf,dr,dz):
    nx = (np.arange(psf.shape[0]) - (psf.shape[0]-1)/2)*dr*1e9
    nz = (np.arange(psf.shape[2]) - (psf.shape[2]-1)/2)*dz*1e9
    
    return nx, nx, nz

def meshgrid4PSF(psf,dr,dz):
    nx, ny, nz = range4PSF(psf,dr,dz)
    X, Y, Z = np.meshgrid(nx, ny, nz, indexing='ij')
    
    return X, Y, Z

def flatten_numbers(Lxs):
    """ Flatten a scalar, list (possibly nested, e.g. [d, [x, y]]) or array
    into a list of floats. None gives an empty list. """
    if Lxs is None:
        return []
    if isinstance(Lxs, (list, tuple)):
        return [v for x in Lxs for v in flatten_numbers(x)]
    return [float(v) for v in np.ravel(np.asarray(Lxs, dtype=float))]

def _num2str(x):
    # integers without decimals (0.0 -> "0", as MATLAB num2str), otherwise the
    # shortest repr that round-trips (unique)
    if np.isfinite(x) and float(x).is_integer():
        return str(int(x))
    return repr(float(x))

def genkey(phasepattern, Lxs=None):
    """ Key under which a PSF is cached: phasepattern followed by the
    number(s) in Lxs. The number formatting is canonical, so that
    0, 0.0, [0], np.array([0.]) all give e.g. "vortex0" (review P11).
    Several numbers (pinhole: [diameter, offsetx, offsety]) are concatenated
    without separator, as before (e.g. "pinhole63300", used in example 8).
    This is ambiguous in principle, but pinhole PSFs are always recalculated
    by setpinhole and accessed via self.PSFph. """
    if Lxs is None:
        return f"{phasepattern}"
    return f"{phasepattern}" + "".join(_num2str(x) for x in flatten_numbers(Lxs))

def focusplaneindex(nz):
    """ 0-based index of the central (focal) z-plane. Equals MATLAB
    ceil(nz/2) and round(nz/2) (1-based) for odd and even nz (review P3, P9). """
    return (int(nz) - 1) // 2

def parse_pinhole_args(*args, **kwargs):
    """ Parse the arguments of PsfVectorial.setpinhole.

    Returns a dict with AU (float), diameter (float/int or None) and offset
    (list of 2 floats). See PsfVectorial.setpinhole for the call forms. """
    names = {'au': 'AU', 'diameter': 'diameter', 'offset': 'offset',
             'lambda': 'lambda', 'lambda_nm': 'lambda'}
    given = {}

    def assign(name, value):
        try:
            canonical = names[str(name).lower()]
        except KeyError:
            raise TypeError(f"setpinhole: unknown parameter {name!r}; "
                            "use AU, diameter or offset") from None
        if canonical in given:
            raise TypeError(f"setpinhole: {canonical} given more than once")
        given[canonical] = value

    if len(args) > 0 and isinstance(args[0], str):
        # MATLAB style name-value pairs: setpinhole("AU", 1, "offset", [x, y])
        if len(args) % 2 != 0:
            raise TypeError("setpinhole: name-value arguments must come in pairs")
        for name, value in zip(args[0::2], args[1::2]):
            assign(name, value)
    else:
        # old Python positional signature (lambda_nm, AU, diameter, offset)
        if len(args) > 4:
            raise TypeError("setpinhole: too many positional arguments")
        for name, value in zip(('lambda', 'AU', 'diameter', 'offset'), args):
            assign(name, value)
    for name, value in kwargs.items():
        assign(name, value)

    if given.get('lambda') is not None:
        import warnings
        warnings.warn("PsfVectorial.setpinhole: lambda is ignored, the Airy "
                      "unit is computed with sys['loem'] and sys['NA'].",
                      stacklevel=3)

    AU = given.get('AU', 1)
    AU = 1. if AU is None else float(flatten_numbers(AU)[0])

    diameter = given.get('diameter', None)
    if diameter is not None:
        d = flatten_numbers(diameter)
        if len(d) == 0:
            diameter = None  # [] as in MATLAB: compute from AU
        elif len(d) != 1:
            raise ValueError('PSF_vectorial.setpinhole: diameter needs to be a scalar')
        else:
            diameter = int(d[0]) if d[0].is_integer() else d[0]

    offset = given.get('offset', None)
    offset = [0., 0.] if offset is None else flatten_numbers(offset)
    if len(offset) != 2:
        raise ValueError('PSF_vectorial.setpinhole: offset needs to have two entries [x,y]')

    return {'AU': AU, 'diameter': diameter, 'offset': offset}

class PsfVectorial(Psf):
    """
    PSF class that uses a 3D volume to describe the PSF.
    Should only be used with single-channel data.
    """
    def __init__(self, parameters=None) -> None:
        super().__init__()
        
        if parameters is None:
            import yaml

            base_path = pathlib.Path(__file__).parent.parent
            param_path = os.path.join(base_path, 'settings/default_microscope.yaml')

            with open(param_path, 'r') as fn:
                self.parameters = yaml.load(fn, Loader=yaml.FullLoader)
        else:
            self.parameters = parameters
        self.PSFs = {}
        self.PSFph = None
        self.normfactgauss = None
        self.pinholepar = None
        self.sigma = 310/2.355
        self.fwhm = 310

    def setpar(self, **kwargs):
        # # overwrite any of the parameter fields if they exist
        # intersection_keys = list(self.parameters.keys() & kwargs.keys())

        # for key in intersection_keys:
        #     self.parameters[key].update(kwargs[key])

        # # otherwise add to addpar
        # exclusive_keys = list(set(kwargs.keys()) - set(self.parameters.keys()))
        # if len(exclusive_keys) > 0:
        #     if 'addpar' not in self.parameters.keys():
        #         self.parameters['addpar'] = {}
        #     for key in exclusive_keys:
        #         self.parameters['addpar'][key] = kwargs[key]

        # if len(intersection_keys) > 0:
        #     # recalculate
        #     self.PSFs = {}
        #     self.normfactgauss = None
        #     if self.pinholepar is not None:
        #         self.setpinhole(**self.pinholepar)
        fn = kwargs.keys()
        fnpar = self.parameters.keys()

        recalculate = False
        for k in fn:
            assigned = False
            for j in fnpar:
                if k in self.parameters[j].keys():
                    try:
                        if self.parameters[j][k] != kwargs[k]:
                            self.parameters[j][k] = kwargs[k]
                            recalculate = True
                    except ValueError:
                        # probably an array
                        if np.any(self.parameters[j][k] != kwargs[k]):
                            self.parameters[j][k] = kwargs[k]
                            recalculate = True
                    assigned = True
            if not assigned:
                self.parameters['addpar'][k] = kwargs[k]

        if recalculate:
            self.PSFs = {}
            self.normfactgauss = None
            if self.pinholepar is not None:
                self.setpinhole(**self.pinholepar)

    def intensity(self, flpos, patternpos, phasepattern, L=None):
        if L is None:
            L = 0
        key = genkey(phasepattern, L)

        try:
            psfint = self.PSFs[key]
        except KeyError:
            key = self.calculatePSFs(phasepattern, L)
            psfint = self.PSFs[key]

        flposrel = flpos - patternpos
        iexc = psfint.interp(flposrel) + self.zerooffset
        iexc = np.maximum(iexc,0)
        try:
            phfac = self.PSFs[self.PSFph].interp(flpos)
        except KeyError:
            phfac = np.ones_like(iexc)
        idet = iexc * phfac

        return idet, phfac
    
    def calculatePSFs(self, phasepattern, Lxs=None, forcecalculation=False):
        if Lxs is None:
            # safety, but not so safe so alert the user
            Lxs = 0
            print("Warning! Unknown Lxs. Using a default of 0.")
        key = genkey(phasepattern, Lxs)

        if key in self.PSFs and not forcecalculation:
            return key

        # numbers in Lxs as a flat list of floats; Lx[0] is the scalar zero
        # position (halfmoon, tophat) or the pinhole diameter. Avoids
        # float(<array>), which fails for numpy >= 2.4 (review P2, E1)
        Lx = flatten_numbers(Lxs)
        if len(Lx) == 0:
            Lx = [0.]
        
        intmethod = 'cubic' # linear,cubic?
        bounds_error = False
        extraolation_method = None  # If None, extrapolate
        # extraolation_method = 0.0
        
        print(f"{key}, ", end="")

        # work on copies: the PSF calculation must not change the stored
        # parameters (MATLAB value semantics, review P4)
        opt = copy.deepcopy(self.parameters['opt'])
        out = copy.deepcopy(self.parameters['addpar'])
        sys = copy.deepcopy(self.parameters['sys'])

        fwhm = 0.51*sys['lo']/sys['NA']*1e9
        self.sigma = fwhm/2.35

        if self.normfactgauss is None:
            sys['Ei'] = ['circular']
            outc = effField(sys, out, opt)
            outc = effIntensity(sys, outc)
            # focal plane; MATLAB ceil(nz/2) is 1-based (review P3)
            zmid = focusplaneindex(outc['I'].shape[2])
            self.normfactgauss=np.max(outc['I'][:,:,zmid])  # normalized to max =1

        if phasepattern == "flat":
            sys['Ei'] = ['circular']
            sys = addzernikeaberrations(sys,out)
            out = effField(sys, out, opt)
            out = effIntensity(sys,out)
            PSF = out['I'].squeeze()/self.normfactgauss
            PSF = self.beadsize(PSF, sys['beadradius'])
            PSFdonut = PSFStruct()
            PSF, PSFdonut.normalization = normpsf(PSF)
            xx, yy, zz = range4PSF(PSF,out['dr'],out['dz'])
            # PSFdonut.interp = RegularGridInterpolator((xx, yy, zz), 
            #                                            PSF, 
            #                                            method = intmethod, 
            #                                            bounds_error = bounds_error,
            #                                            fill_value = extraolation_method)
            PSFdonut.interp = Interpolator((xx, yy, zz), 
                                            PSF, 
                                            method = intmethod)
            self.PSFs[key] = PSFdonut
        elif "halfmoon" in phasepattern:
            # convert L into phase
            dxdphi = 1.4  # nm/degree, from LSA paper Deguchi
            # dzdphi = -3.6  #nm/degree
            sys['delshift'] = np.deg2rad(Lx[0]/dxdphi)
            sys['Ei'] = ['halfmoon', 'linear']
            sys = addzernikeaberrations(sys, out)
            out = effField(sys, out, opt)
            out = effIntensity(sys, out)
            PSF = out['I'].squeeze()/self.normfactgauss
            PSF = self.beadsize(PSF, sys['beadradius'])
            PSFx = PSFStruct()
            PSFy = PSFStruct()
            PSF, PSFx.normalization = normpsf(PSF)
            xx, yy, zz = range4PSF(PSF,out['dr'],out['dz'])
            # PSFx.interp = RegularGridInterpolator((xx, yy, zz), 
            #                                        PSF.transpose(1,0,2), 
            #                                        method = intmethod, 
            #                                        bounds_error = bounds_error,
            #                                        fill_value = extraolation_method)
            # PSFy.interp = RegularGridInterpolator((xx, yy, zz), 
            #                                        PSF, 
            #                                        method = intmethod, 
            #                                        bounds_error = bounds_error,
            #                                        fill_value = extraolation_method)   
            PSFx.interp = Interpolator((xx, yy, zz), PSF.transpose(1,0,2))
            PSFy.interp = Interpolator((xx, yy, zz), PSF)
            PSFy.normalization = PSFx.normalization
            self.PSFs[genkey("halfmoonx",Lxs)] = PSFx
            self.PSFs[genkey("halfmoony",Lxs)] = PSFy
        elif phasepattern == "pinhole":
            sys['Ei'] = ['circular']
            sys = addzernikeaberrations(sys, out)
            phdiameter = Lx[0]
            if len(Lx) == 3:
                phpos = [Lx[1], Lx[2]]
            else:
                phpos = [0, 0]
            out = effField(sys, out, opt)
            out = effIntensity(sys, out)
            psfg = out['I'].squeeze()
            # focal plane; MATLAB round(end/2) is 1-based (review P9)
            norm = psfg[:,:,focusplaneindex(psfg.shape[2])].sum()
            psfg /= norm
            pixelsize = opt['pixSize']*1e9
            nx = np.arange(psfg.shape[0])
            nx = (nx-np.mean(nx))*pixelsize
            Xk, Yk = np.meshgrid(nx, nx) 
            kernel = np.double(((Xk - phpos[1])**2 + (Yk - phpos[0])**2) < (phdiameter / 2)**2)
            # print(kernel.shape, psfg.shape)
            psfph = conv2fft(psfg, kernel)
            xx, yy, zz = range4PSF(psfph, out['dr'], out['dz'])
            PSFdonut = PSFStruct()
            # PSFdonut.interp = RegularGridInterpolator((xx, yy, zz),
            #                                           psfph, 
            #                                           method = intmethod, 
            #                                           bounds_error = bounds_error,
            #                                           fill_value = extraolation_method)
            PSFdonut.interp = Interpolator((xx, yy, zz), psfph)
            self.PSFs[key] = PSFdonut
        elif phasepattern == "tophat":
            dzdphi = -3.6  #nm/degree
            sys['delshift'] = np.deg2rad(Lx[0]/dzdphi)
            sys['Ei'] = ['pishift', 'circular']
            sys = addzernikeaberrations(sys, out)
            out = effField(sys, out, opt)
            out = effIntensity(sys, out)
            PSF = out['I'].squeeze()/self.normfactgauss
            PSF = self.beadsize(PSF, sys['beadradius'])
            PSFdonut = PSFStruct()
            PSF, PSFdonut.normalization = normpsf(PSF)
            xx, yy, zz = range4PSF(PSF,out['dr'],out['dz'])
            # PSFdonut.interp = RegularGridInterpolator((xx, yy, zz), 
            #                                            PSF, 
            #                                            method = intmethod, 
            #                                            bounds_error = bounds_error,
            #                                            fill_value = extraolation_method)
            PSFdonut.interp = Interpolator((xx, yy, zz), PSF)
            self.PSFs[key] = PSFdonut
        elif phasepattern == "vortex":
            sys['Ei'] = ['phaseramp', 'circular']
            sys = addzernikeaberrations(sys, out)
            out = effField(sys, out, opt)
            out = effIntensity(sys, out)
            PSF = out['I'].squeeze()/self.normfactgauss
            PSF = self.beadsize(PSF, sys['beadradius'])
            PSFdonut = PSFStruct()
            PSF, PSFdonut.normalization = normpsf(PSF)
            xx, yy, zz = range4PSF(PSF, out['dr'], out['dz'])
            # print(xx.shape, yy.shape, zz.shape, PSF.shape, PSF.dtype, np.sum(np.isnan(PSF)))
            # PSFdonut.interp = RegularGridInterpolator((xx, yy, zz), 
            #                                           PSF, 
            #                                           method = intmethod, 
            #                                           bounds_error = bounds_error,
            #                                           fill_value = extraolation_method)
            PSFdonut.interp = Interpolator((xx, yy, zz), PSF)
            self.PSFs[key] = PSFdonut
        else:
            raise UserWarning(f"{phasepattern} PSF name not defined.")
        
        return key


    def beadsize(self, psf, R):
        if R == 0:
            return psf
        
        dr = self.parameters['addpar']['dr']
        dz = self.parameters['addpar']['dz']
        
        nx = np.arange(psf.shape[0])
        nx = (nx - np.mean(nx)) * dr
        
        ny = np.arange(psf.shape[1])
        ny = (ny - np.mean(ny)) * dr
        
        nz = np.arange(psf.shape[2])
        nz = (nz - np.mean(nz)) * dz
        
        X, Y, Z = np.meshgrid(nx, ny, nz)
        circpsf = np.double((X**2 + Y**2 + Z**2) <= R**2)
        circpsf /= np.sum(circpsf)
        
        psfo = convnfft(psf, circpsf)
        
        return psfo
    
    def setpinhole(self, *args, **kwargs):
        """
        Sets the pinhole (detection PSF convolved with a disc), as MATLAB
        PsfVectorial.setpinhole(obj, 'AU', 1, 'diameter', [], 'offset', [0 0]).

        Parameters (name-value, all optional)
        ----------
        AU (float): pinhole diameter in Airy units at the emission wavelength
            sys['loem'] (default: 1). Used if diameter is not given.
        diameter (float or None): pinhole diameter in nm (default: None,
            computed from AU).
        offset (2 entries): pinhole offset [x, y] in nm (default: [0, 0]).
        lambda_nm / lambda: accepted for compatibility but ignored (as in
            MATLAB); the Airy unit is computed with sys['loem'].

        Accepted call forms:
            setpinhole(AU=1), setpinhole(diameter=600, offset=[100, 0])
            setpinhole("AU", 1, "offset", [360, 0])   # MATLAB style
            setpinhole(600, 1)    # old positional (lambda_nm, AU, diameter, offset)
        """
        par = parse_pinhole_args(*args, **kwargs)
        AU, diameter, offset = par['AU'], par['diameter'], par['offset']
        
        # Compute diameter if not provided
        if diameter is None:
            diameter = int(np.round(AU*1.22*self.parameters['sys']['loem']*1e9/self.parameters['sys']['NA']))
            # print(f"calculated diameter is: {diameter}")

        phdefined = self.PSFph is not None and self.pinholepar is not None
        notchanged = (phdefined and (diameter == self.pinholepar['diameter'])
                      and np.array_equal(np.asarray(offset, dtype=float),
                                         np.asarray(self.pinholepar['offset'], dtype=float)))
        calculated = notchanged and genkey('pinhole', [diameter, *offset]) in self.PSFs.keys()

        if not calculated:
            self.PSFph = self.calculatePSFs('pinhole',
                                            Lxs = [diameter,*offset],
                                            forcecalculation=True)

        self.pinholepar = {}
        self.pinholepar['offset'] = offset
        self.pinholepar['diameter'] = diameter

    def imagestack(self, key, show=False):
        if key not in self.PSFs.keys():
            key = self.calculatePSFs(key, 0)
        psf = self.PSFs[key]
        vout = psf.interp.values

        if self.PSFph is not None:
            # Apply pinhole
            phpsf = self.PSFs[self.PSFph]
            vout = vout*phpsf.interp.values

        if show:
            from ..tools import imx
            imx(vout.transpose(1,0,2))

        return vout.transpose(1,0,2), psf.interp.grid
    
    def normfactor(self, phasemask, number):
        return self.PSFs[genkey(phasemask, number)].normalization