#!/usr/bin/env python
##############################################################################
#
# PDFgui            by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2006 trustees of the Michigan State University.
#                   All rights reserved.
#
# File coded by:    Pavol Juhas, Jiwu Liu
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE.txt for license information.
#
##############################################################################
"""Class Calculation for performing PDF simulation from model
structure."""

import math
import pickle

import numpy

from diffpy.pdfgui.control.controlerrors import ControlConfigError, ControlKeyError, ControlValueError
from diffpy.pdfgui.control.molecularpdf import (
    moleculeStructure,
    setAtomIsotropicU,
    structureWithIsotropicU,
    structureWithSelectedIsotropicU,
)
from diffpy.pdfgui.control.magneticpdf import (
    MAGNETIC_K_COMPONENTS,
    calculate_mpdf,
    uses_normalized_mpdf,
)
from diffpy.pdfgui.control.pdfcomponent import PDFComponent
from diffpy.pdfgui.control.pdffitsharp import apply_pdffit_sharpness
from diffpy.pdfgui.utils import safeCPickleDumps

from diffpy.srreal.pdfcalculator import PDFCalculator, DebyePDFCalculator
from diffpy.srreal.structureadapter import nometa
from diffpy.srfit.pdf import DebyePDFGenerator, PDFGenerator


class Calculation(PDFComponent):
    """Perform a theoretical computation of PDF from model structure.

    Data members:

    rmin   -- read-only lower boundary of rcalc, change with setRGrid()
    rstep  -- read-only r-grid step, use setRGrid() to change it
    rmax   -- read-only upper boundary of rcalc, change with setRGrid()
    rlen   -- read-only number of r points, set by setRGrid().
              This is retained for project compatibility.
    rcalc  -- list of r values, this is set after calculation is finished
    Gcalc  -- list of calculated G values
    stype  -- scattering type, 'X' or 'N'
    pctype -- PDF calculator type, 'PC' or 'DPC', to use RealSpacePC
              or DebyePC.
    qmax   -- maximum value of Q in inverse Angstroms.  Termination ripples
              are ignored for qmax=0.
    qmin   -- minimum value of Q in inverse Angstroms.  Default qmin=0.
    qdamp  -- specifies width of Gaussian damping factor in pdf_obs due
              to imperfect Q resolution
    qbroad -- quadratic peak broadening factor related to dataset
    spdiameter -- particle diameter for shape damping function.
              Note: this attribute has been moved to FitStructure and is
              maintained only for backward compatible reading of PDFgui
              project files.
    dscale -- total scale factor
    """

    DEBYE_UNTRUNCATED_QMAX = 10000.0

    def __init__(self, name):
        """Initialize Calculation.

        name -- calculation name
        """
        PDFComponent.__init__(self, name)

        # rmin, rstep, rmax, rlen, rcalc
        self.setRGrid(rmin=0.1, rstep=0.01, rmax=10.0)
        self.rcalc = []
        self.Gcalc = []
        self.stype = "X"
        self.pctype = "PC"  # default use PDF real space calculator
        # user must specify qmax to get termination ripples
        self.qmax = 0.0
        self.qmin = 0.0
        self.qdamp = 0.001
        self.qbroad = 0.0
        self.spdiameter = None
        self.dscale = 1.0
        self.cmiresults = None
        self.molecular_components = {}
        self.mpdf_normalized = False
        return

    def _getStrId(self):
        """Make a string identifier.

        return value: string id
        """
        return "c_" + self.name

    def setRGrid(self, rmin=None, rstep=None, rmax=None):
        """Change specified r-grid parameters (rmin, rstep, rmax).
        Adjust rmax for integer number of steps.

        rmin  -- new low rcalc boundary
        rstep -- new r-grid step
        rmax  -- new maximum rcalc, slightly adjusted to accommodate rstep

        No return value.
        Raise ControlValueError for invalid range specification.
        """
        if rmin is None:
            rmin = self.rmin
        if rstep is None:
            rstep = self.rstep
        if rmax is None:
            rmax = self.rmax
        rstep = float(rstep)
        # check if arguments are valid
        if not rmin > 0:
            emsg = "Low range boundary must be positive."
            raise ControlValueError(emsg)
        if not rmin < rmax:
            emsg = "Invalid range boundaries."
            raise ControlValueError(emsg)
        if rstep <= 0.0:
            emsg = "Invalid value of rstep, rstep must be positive."
            raise ControlValueError(emsg)
        # find number of r bins
        nbins = int(math.ceil((rmax - rmin) / rstep))
        # check for overshot due to round-off
        epsilonr = 1.0e-8 * rstep
        deltarmax = abs(rmin + (nbins - 1) * rstep - rmax)
        if nbins > 1 and deltarmax < epsilonr:
            nbins -= 1
        # All went well, let us go ahead and set the attributes.
        self.rmin = rmin
        self.rstep = rstep
        self.rmax = rmin + nbins * rstep
        self.rlen = nbins + 1
        return

    def start(self):
        """Entry function for calculation."""
        from diffpy.pdfgui.control.fitting import getEngineExceptions, handleEngineException

        try:
            self.calculate()
        except getEngineExceptions() as error:
            gui = self.owner.controlCenter.gui
            handleEngineException(error, gui)

        # inform gui of change ( when engine calculation fails, it will update gui as well )
        gui = self.owner.controlCenter.gui
        if gui:
            gui.postEvent(gui.OUTPUT, None)
            gui.postEvent(gui.PLOTNOW, self)
        return

    def _newCalculator(self):
        """Create and configure a srreal PDF calculator."""
        if self.pctype == "PC":
            pc = PDFCalculator()
        elif self.pctype == "DPC":
            pc = DebyePDFCalculator()
        else:
            raise ControlValueError("Unknown PDF calculator type %r" % self.pctype)

        if self.stype == "N":
            pc.scatteringfactortable = "neutron"
        elif self.stype != "X":
            raise ControlValueError("Unknown scattering type %r" % self.stype)

        qmax = self._calculationQmax()
        pc.qmax = qmax
        pc.qmin = self.qmin
        pc.qdamp = self.qdamp
        pc.qbroad = self.qbroad
        pc.rmin = self.rmin
        pc.rmax = self.rmax
        pc.rstep = self.rstep
        pc.scale = self.dscale
        return pc

    def _calculationQmax(self):
        """Return internal qmax value for PDF calculation engines."""
        return self.DEBYE_UNTRUNCATED_QMAX if self.qmax <= 0.0 else self.qmax

    def _newDebyeCalculator(self):
        """Create and configure a Debye PDF calculator."""
        pctype = self.pctype
        self.pctype = "DPC"
        try:
            pc = self._newCalculator()
        finally:
            self.pctype = pctype
        return pc

    def _configurePhaseCalculator(self, pc, struc, apply_pair_selection=True):
        """Apply phase-specific PDFgui options to a srreal calculator."""
        pc.delta1 = struc.getvar("delta1")
        pc.delta2 = struc.getvar("delta2")
        if struc.getvar("spdiameter"):
            pc.addEnvelope("sphericalshape")
            pc.spdiameter = struc.getvar("spdiameter")
        if struc.getvar("stepcut"):
            pc.addEnvelope("stepcut")
            pc.stepcut = struc.getvar("stepcut")
        apply_pdffit_sharpness(pc, struc)
        if apply_pair_selection:
            struc.applyCMIPairSelection(pc)
        return pc

    def _structureWithIsotropicU(self, struc, uiso):
        """Return a structure copy with all atoms set to isotropic ADP."""
        return structureWithIsotropicU(struc, uiso)

    def _structureWithSelectedIsotropicU(self, struc, uiso, indices):
        """Return a structure copy with selected atoms set to isotropic ADP."""
        return structureWithSelectedIsotropicU(struc, uiso, indices)

    def _setAtomIsotropicU(self, atom, uiso):
        """Set one atom to isotropic ADP."""
        setAtomIsotropicU(atom, uiso)
        return

    def _molecularPDFStructure(self, struc, uiso):
        """Return selected molecule atoms as an isolated structure copy."""
        return moleculeStructure(struc, uiso)[0]

    def _newMolecularPDFGenerator(self, name, pctype):
        """Create and configure a srfit PDF generator for molecular calculation."""
        if pctype == "PC":
            generator = PDFGenerator(name)
        elif pctype == "DPC":
            generator = DebyePDFGenerator(name)
        else:
            raise ControlValueError("Unknown PDF calculator type %r" % pctype)
        if self.stype == "N":
            generator.setScatteringType("N")
        elif self.stype != "X":
            raise ControlValueError("Unknown scattering type %r" % self.stype)
        generator.setQmax(self._calculationQmax())
        generator.setQmin(self.qmin)
        generator.qdamp.value = self.qdamp
        generator.qbroad.value = self.qbroad
        generator.scale.value = self.dscale
        return generator

    def _configureMolecularPDFGenerator(self, generator, struc):
        """Apply phase-specific PDFgui options to a molecular generator."""
        # Match the standard DiffPy-CMI molecular PDF protocol:
        # mol + wcrst - wmol use ADP broadening only, with no PDFgui
        # correlated-motion or shape-envelope modifiers.
        return

    def _calculateMolecularPDFPhase(self, pc, struc):
        """Calculate one molecular PDF phase using Gm + Gc - Gmprime."""
        uintra = struc.getvar("uintra")
        uinter = struc.getvar("uinter")
        molecule_indices = struc.getMoleculeAtomIndices()
        molecule_intra = self._molecularPDFStructure(struc, uintra)
        crystal_inter = self._structureWithSelectedIsotropicU(struc, uinter, molecule_indices)
        molecule_inter = self._molecularPDFStructure(struc, uinter)

        r_gc = numpy.arange(self.rmin, self.rmax, self.rstep)
        # Gm/Gmprime are isolated molecules; Gc is the periodic crystal term.
        gm_calc = self._newMolecularPDFGenerator("gm", "DPC")
        gc_calc = self._newMolecularPDFGenerator("gc", "PC")
        gmp_calc = self._newMolecularPDFGenerator("gmp", "DPC")
        for generator, phase in (
            (gm_calc, molecule_intra),
            (gc_calc, crystal_inter),
            (gmp_calc, molecule_inter),
        ):
            generator.setStructure(phase)
            self._configureMolecularPDFGenerator(generator, struc)

        g_gm = gm_calc(r_gc)
        g_gc = gc_calc(r_gc)
        g_gmp = gmp_calc(r_gc)
        g_total = g_gm + g_gc - g_gmp
        self.molecular_components[struc.name] = {
            "r": r_gc.tolist(),
            "Gm": g_gm.tolist(),
            "Gc": g_gc.tolist(),
            "Gmprime": g_gmp.tolist(),
            "Ginter": (g_gc - g_gmp).tolist(),
        }
        return r_gc, g_total

    def _calculateMagneticPhase(self, struc):
        """Calculate one magnetic PDF phase from its structure and site settings."""
        return calculate_mpdf(
            struc.magnetic_source,
            self.rmin,
            self.rmax,
            self.rstep,
            normalized=uses_normalized_mpdf(self),
            qmin=self.qmin,
            qmax=self.qmax,
            qdamp=self.qdamp,
            magnetic_ions=struc.magnetic_ions,
            magnetic_atoms=struc.magnetic_atoms,
            kvector=struc.magneticKVectorToModel(
                tuple(struc.getvar(key) for key in MAGNETIC_K_COMPONENTS)
            ),
            ordscale=struc.getvar("ordscale"),
            parascale=struc.getvar("parascale"),
            phase=struc,
        )

    def calculate(self):
        """Perform calculation with diffpy.srreal."""
        # clean up old results
        self.rcalc = []
        self.Gcalc = []
        self.molecular_components = {}

        # do the job
        if len(self.owner.strucs) == 0:
            raise ControlConfigError("No structure is given for calculation")
        # make sure parameters are initialized
        self.owner.updateParameters()

        if getattr(self.owner, "hasMagneticMode", lambda: False)():
            self.owner.applyParameters()
            r_list = []
            g_list = []
            for struc in self.owner.strucs:
                r, g = self._calculateMagneticPhase(struc)
                r_list.append(r)
                g_list.append(g * struc.getvar("pscale"))
            self.rcalc = r_list[0].tolist()
            self.Gcalc = numpy.sum(g_list, axis=0).tolist()
            self.cmiresults = self._formatCMIResults()
            return

        pc = self._newCalculator()

        # load structure and disable metadata using the nometa function
        # and set any calculator attributes as needed as above
        r_list = []
        g_list = []
        self.owner.applyParameters()
        for struc in self.owner.strucs:
            # pc is for one calculation. the common setting
            # pc_temp is for each phase, specific setting
            if struc.hasMolecularMode():
                r, g = self._calculateMolecularPDFPhase(pc, struc)
            else:
                pc_temp = self._configurePhaseCalculator(pc.copy(), struc)
                r, g = pc_temp(nometa(struc))
            g = g * struc.getvar("pscale")
            r_list.append(r)
            g_list.append(g)

        # get results

        self.rcalc = r_list[0].tolist()  # r0, r1, r2 are the same, so just use r0
        # sum up multi-phase PDFs
        gsum = 0
        for i in range(len(self.owner.strucs)):
            gsum += g_list[i]
        self.Gcalc = gsum.tolist()
        self.cmiresults = self._formatCMIResults()

        return

    def _formatCMIResults(self):
        """Return CMI calculation status text for the GUI output panel."""
        lines = [
            "=============================== CMI RESULTS ==================================",
            " Allocated PDF data set 1  (r = %.6g to %.6g A, %i points) ..."
            % (self.rmin, self.rmax, len(self.rcalc)),
            " Calculating PDF ...",
            "============================ END OF CMI RESULTS ==============================",
            "",
        ]
        return "\n".join(lines) + "\n"

    def write(self, filename):
        """Write this calculated PDF to a file.

        filename -- name of file to write to

        No return value.
        """
        txt = self.writeStr()
        f = open(filename, "w")
        f.write(txt)
        f.close()
        return

    def writeStr(self):
        """String representation of calculated PDF.

        Returns data string
        """
        import time
        from getpass import getuser

        lines = []
        # write metadata
        lines.extend(
            [
                "History written: " + time.ctime(),
                "produced by " + getuser(),
                "##### PDFgui calculation",
            ]
        )
        if self.stype == "X":
            lines.append("stype=X  x-ray scattering")
        elif self.stype == "N":
            lines.append("stype=N  neutron scattering")
        # pctype
        if self.pctype == "PC":
            lines.append("pctype=PC  real space PDF calculator")
        elif self.pctype == "DPC":
            lines.append("pctype=DPC  Debye PDF calculator")
        # dscale
        if self.dscale:
            lines.append("dscale=%g" % self.dscale)
        # qmax
        if self.qmax == 0:
            qmax_line = "qmax=0   correction not applied"
        else:
            qmax_line = "qmax=%.2f" % self.qmax
        lines.append(qmax_line)
        # qmin
        if self.qmin == 0:
            qmin_line = "qmin=0"
        else:
            qmin_line = "qmin=%.2f" % self.qmin
        lines.append(qmin_line)
        # qdamp
        if isinstance(self.qdamp, float):
            lines.append("qdamp=%g" % self.qdamp)
        # qbroad
        if self.qbroad:
            lines.append("qbroad=%g" % self.qbroad)
        # write data:
        lines.append("##### start data")
        lines.append("#L r(A) G(r)")
        for i in range(len(self.rcalc)):
            lines.append("%g %g" % (self.rcalc[i], self.Gcalc[i]))
        # lines are ready here
        datastring = "\n".join(lines) + "\n"
        return datastring

    def load(self, z, subpath):
        """Load data from a zipped project file.

        z       -- zipped project file
        subpath -- path to its own storage within project file

        returns a tree of internal hierarchy
        """
        config = pickle.loads(z.read(subpath + "config"), encoding="latin1")
        self.rmin = config["rmin"]
        self.rstep = config["rstep"]
        self.rmax = config["rmax"]
        self.rlen = config["rlen"]
        self.rcalc = config["rcalc"]
        self.Gcalc = config["Gcalc"]
        self.stype = config["stype"]
        self.pctype = config.get("pctype", "PC")
        self.qmax = config["qmax"]
        self.qmin = config.get("qmin", 0.0)
        self.qdamp = config.get("qdamp", config.get("qsig"))
        self.qbroad = config.get("qbroad", config.get("qalp", 0.0))
        self.spdiameter = config.get("spdiameter")
        self.dscale = config["dscale"]
        self.mpdf_normalized = config.get("mpdf_normalized", False)
        return

    def save(self, z, subpath):
        """Save data from a zipped project file.

        z       -- zipped project file
        subpath -- path to its own storage within project file
        """
        config = {
            "rmin": self.rmin,
            "rstep": self.rstep,
            "rmax": self.rmax,
            "rlen": self.rlen,
            "rcalc": self.rcalc,
            "Gcalc": self.Gcalc,
            "stype": self.stype,
            "pctype": self.pctype,
            "qmax": self.qmax,
            "qmin": self.qmin,
            "qdamp": self.qdamp,
            "qbroad": self.qbroad,
            "dscale": self.dscale,
            "mpdf_normalized": self.mpdf_normalized,
        }
        z.writestr(subpath + "config", safeCPickleDumps(config))
        return

    def copy(self, other=None):
        """Copy self to other. if other is None, create new instance.

        other -- reference to other object

        returns reference to copied object
        """
        if other is None:
            other = Calculation(self.name)

        # rcalc and Gcalc may be assigned, they get replaced by new lists
        # after every calculation
        assign_attributes = (
            "rmin",
            "rstep",
            "rmax",
            "rlen",
            "rcalc",
            "Gcalc",
            "stype",
            "pctype",
            "qmax",
            "qmin",
            "qdamp",
            "qbroad",
            "dscale",
            "molecular_components",
            "mpdf_normalized",
        )
        copy_attributes = ()
        for a in assign_attributes:
            setattr(other, a, getattr(self, a))
        for a in copy_attributes:
            setattr(other, a, copy.copy(getattr(self, a)))
        return other

    def getYNames(self):
        """Get names of data item which can be plotted as y.

        returns a name str list
        """
        return [
            "Gcalc",
        ]

    def getXNames(self):
        """Get names of data item which can be plotted as x.

        returns a name str list
        """
        return [
            "r",
        ]

    def getData(self, dataname, step=None):
        """Get Calculation data member.

        name -- data item name
        step -- ignored, just for compatibility with Organizer.getData()

        returns data object, be it a single number, a list, or a list of list
        """
        if dataname not in ["rcalc", "Gcalc"]:
            emsg = "%s is not valid dataname" % dataname
            raise ControlKeyError(emsg)
        return self.__dict__[dataname]

    def getMetaDataNames(self):
        """Return all applicable meta data names."""
        # FIXME: Currently we haven't thought about this
        return []

    def getMetaData(self, name):
        """Get meta data value.

        name -- meta data name
        returns meta data value
        """
        return None


# End of class Calculation

# simple test code
if __name__ == "__main__":
    Calculation("name")

# End of file
