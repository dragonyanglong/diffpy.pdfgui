#!/usr/bin/env python
##############################################################################
#
# PDFgui            by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2006 trustees of the Michigan State University.
#                   All rights reserved.
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE.txt for license information.
#
##############################################################################
"""PDFfit-compatible peak sharpness helpers for CMI calculators."""

from diffpy.srreal.peakwidthmodel import PeakWidthModel


class PdffitSharpPeakWidthModel(PeakWidthModel):
    """Apply PDFfit ``sratio``/``rcut`` broadening to a peak width model.

    PDFfit2 applies ``sratio`` while accumulating pair peaks.  If the pair
    distance is below ``rcut``, the pair peak sigma is multiplied by
    ``sratio``.  srreal peak-width models return FWHM rather than sigma, but
    scaling FWHM by the same ratio is equivalent for Gaussian peaks.
    """

    def __init__(self, base, sratio=1.0, rcut=0.0):
        PeakWidthModel.__init__(self)
        self.base = base
        self.sratio = float(sratio)
        self.rcut = float(rcut)
        return

    def calculate(self, bond_generator):
        """Return FWHM for one bond, with PDFfit short-range scaling."""
        width = self.base.calculate(bond_generator)
        if self.rcut > 0.0 and bond_generator.distance() < self.rcut:
            width *= self.sratio
        return width

    def maxWidth(self, *args):
        """Return a conservative upper width bound for srreal cropping."""
        width = self.base.maxWidth(*args)
        if self.rcut > 0.0:
            width *= max(1.0, self.sratio)
        return width

    def clone(self):
        """Return a copy compatible with srreal calculator cloning."""
        return self.__class__(self.base.clone(), self.sratio, self.rcut)


def apply_pdffit_sharpness(calculator, struc, force=False):
    """Install PDFfit ``sratio``/``rcut`` handling on a srreal calculator.

    Return the installed peak width model or ``None`` when the structure uses
    default values and no PDFfit sharpness correction is needed.
    """
    sratio = struc.getvar("sratio")
    rcut = struc.getvar("rcut")
    if not force and (rcut <= 0.0 or sratio == 1.0):
        return None
    model = PdffitSharpPeakWidthModel(calculator.peakwidthmodel.clone(), sratio=sratio, rcut=rcut)
    calculator.peakwidthmodel = model
    return model


# End of file
