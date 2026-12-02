#!/usr/bin/env python
##############################################################################
#
# PDFgui            by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2006 trustees of the Michigan State University.
#                   All rights reserved.
#
# File coded by:    Jiwu Liu
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE.txt for license information.
#
##############################################################################

from __future__ import print_function

import pickle
import re
import threading
import time
import copy

import numpy as np

from diffpy.pdfgui.control.controlerrors import ControlError, ControlStatusError, ControlValueError
from diffpy.pdfgui.control.fitstructure import LATTICE_VARIABLES
from diffpy.pdfgui.control.magneticpdf import (
    MAGNETIC_FIT_PARAMETERS,
    MAGNETIC_K_COMPONENTS,
    create_mpdf_model,
    get_magnetic_kvector,
    magnetic_fit_function,
    magnetic_moment_variable,
    uses_normalized_mpdf,
)
from diffpy.pdfgui.control.molecularpdf import (
    moleculeStructure,
    setAtomIsotropicU,
    structureWithIsotropicU,
    structureWithSelectedIsotropicU,
)
from diffpy.pdfgui.control.organizer import Organizer
from diffpy.pdfgui.control.pdffitsharp import apply_pdffit_sharpness
from diffpy.pdfgui.utils import atomic_mass, safeCPickleDumps

from diffpy.srfit.fitbase import FitContribution, FitRecipe, FitResults, Profile
from diffpy.srfit.fitbase.parameter import ParameterAdapter
from diffpy.srfit.pdf import DebyePDFGenerator, PDFGenerator, PDFParser
from scipy.optimize import leastsq

# helper routines to deal with CMI engine exceptions


def getEngineExceptions():
    """Return exceptions raised by the active CMI refinement backend."""
    return (Exception,)


def handleEngineException(error, gui=None):
    """Common handler of CMI engine exceptions.

    error -- exception raised by the CMI backend
    gui   -- reference to GUI when active
    """
    errorInfo = "(%s)\n%s" % (error.__class__.__name__, str(error))
    # be more verbose for Singular matrix exception
    if "singular matrix" in errorInfo.lower():
        errorInfo += (
            "\n\n"
            "Common reasons are degeneracy in fit parameters,\n"
            "zero thermal factors or fit range starting at zero."
        )
    if gui:
        gui.postEvent(gui.ERROR, "<Engine exception> %s" % errorInfo)
    else:
        print("<Engine exception> %s" % errorInfo)
    return


##############################################################################
class Fitting(Organizer):
    """Fitting controls a local CMI refinement process.
    Fitting will start a new thread to interact with the CMI backend.

    rw:         fitness parameter
    tolerancy:  accuracy requirement
    step:       current refinement step
    res:        fitting result string
    parameters: parameter dictionary
    """

    # Fit status -- mask 0xff
    INITIALIZED = 1
    CONNECTED = 1 << 1
    CONFIGURED = 1 << 2
    DONE = 1 << 3

    # JOB Status -- mask 0xff00
    VOID = 1 << 8
    QUEUED = 1 << 9
    RUNNING = 1 << 10
    PAUSED = 1 << 11

    BOND_LENGTH_HEADER = "=======Calculate Bond Length========="
    BOND_ANGLE_HEADER = "=======Calculate Bond Angle========="

    class Worker(threading.Thread):
        """Worker is the daemon thread of fitting."""

        def __init__(self, fitting):
            """Worker ( self, fitting) --> initialize.

            fitting -- fitting object
            """
            threading.Thread.__init__(self)
            self.fitting = fitting

        def run(self):
            """Overload function from Thread."""
            try:
                self.fitting.run()
            except ControlError as error:
                gui = self.fitting.controlCenter.gui
                if gui:
                    gui.postEvent(gui.ERROR, "<Fitting exception> %s" % error.info)
                else:
                    print("<Fitting exception> %s" % error.info)
            except getEngineExceptions() as error:
                gui = self.fitting.controlCenter.gui
                handleEngineException(error, gui)
            return

    def __init__(self, name):
        """initialize.

        name -- name of this fitting
        """
        Organizer.__init__(self, name)
        self.molecular_mode = False
        self.magnetic_mode = False
        self.mpdf_normalized = False

        # Thread, status, and control variables
        self.thread = None
        self.pauseEvent = threading.Event()
        self.fitStatus = Fitting.INITIALIZED
        self.jobStatus = Fitting.VOID
        self.stopped = False
        self.paused = False

        # Retained for compatibility with older callers that check the
        # attribute; CMI fitting does not allocate an external server.
        self.server = None

        # the CMI server instance.
        self.cmipdfgen = None
        self.cmiprofile = None
        self.cmicontribution = None
        self.cmirecipe = None
        self.cmiresults = None
        self._cmicontexts = []

        # public data members
        self.step = 0
        self.parameters = {}
        self.rw = 1.0
        self.tolerancy = 0.001
        self.res = ""
        self.snapshots = []
        self.res = ""

        # All the calculated data are to be stored in a list.
        # Such flat storage require unique index for each data item
        # self.dataNameDict translate named data to an index
        self.dataNameDict = {}
        self.itemIndex = 0

    def __changeStatus(self, fitStatus=None, jobStatus=None):
        """Change current status of fitting.

        fitStatus -- new  fitting status
        jobStatus -- new thread status
        """
        self.fitStatus = fitStatus or self.fitStatus
        self.jobStatus = jobStatus or self.jobStatus
        if fitStatus or jobStatus:  # either of them is not None
            gui = self.controlCenter.gui
            if gui:
                gui.postEvent(gui.UPDATE, self)
                gui.postEvent(gui.OUTPUT, None)

    def _release(self):
        """Release resources."""
        self.server = None
        self.cmipdfgen = None
        self.cmiprofile = None
        self.cmicontribution = None
        self.cmirecipe = None
        self._cmicontexts = []

    def _getStrId(self):
        """Make a string identifier.

        return value: string id
        """
        return "f_" + self.name

    def copy(self, other=None):
        """Copy self to other. if other is None, create an instance.

        other -- ref to other object
        return value: reference to copied object
        """
        if other is None:
            other = Fitting(self.name)
        import copy

        Organizer.copy(self, other)
        other.molecular_mode = self.hasMolecularMode()
        other.magnetic_mode = self.hasMagneticMode()
        other.mpdf_normalized = getattr(self, "mpdf_normalized", False)
        other.parameters = copy.deepcopy(self.parameters)
        other.snapshots = copy.deepcopy(self.snapshots)
        other.res = copy.deepcopy(self.res)
        other.dataNameDict = copy.deepcopy(self.dataNameDict)
        other.itemIndex = self.itemIndex
        return other

    def setMolecularMode(self, enabled):
        """Enable or disable molecular PDF behavior for this fit."""
        self.molecular_mode = bool(enabled)
        if self.molecular_mode:
            self.magnetic_mode = False
        return

    def hasMolecularMode(self):
        """Return True when this fit uses molecular PDF controls."""
        return bool(getattr(self, "molecular_mode", False))

    def setMagneticMode(self, enabled):
        """Enable or disable magnetic PDF fitting for this fit."""
        self.magnetic_mode = bool(enabled)
        if self.magnetic_mode:
            self.molecular_mode = False
        return

    def hasMagneticMode(self):
        """Return True when this fit uses magnetic PDF calculations."""
        return bool(getattr(self, "magnetic_mode", False))

    def load(self, z, subpath):
        """Load data from a zipped project file.

        z -- zipped project file
        subpath -- path to its own storage within project file

        returns a tree of internal hierarchy
        """
        # subpath = projName/fitName/
        subs = subpath.split("/")
        rootDict = z.fileTree[subs[0]][subs[1]]

        if "parameters" in rootDict:
            from diffpy.pdfgui.control.pdfguicontrol import CtrlUnpickler

            self.parameters = CtrlUnpickler.loads(z.read(subpath + "parameters"))
        if "steps" in rootDict:
            self.itemIndex, self.dataNameDict, self.snapshots = pickle.loads(
                z.read(subpath + "steps"), encoding="latin1"
            )
        if "result" in rootDict:
            self.rw, self.res = pickle.loads(z.read(subpath + "result"), encoding="latin1")
        if "molecular_mode" in rootDict:
            self.molecular_mode = z.read(subpath + "molecular_mode").decode("ascii").strip() == "1"
        if "magnetic_mode" in rootDict:
            self.magnetic_mode = z.read(subpath + "magnetic_mode").decode("ascii").strip() == "1"
        if "mpdf_normalized" in rootDict:
            self.mpdf_normalized = z.read(subpath + "mpdf_normalized").decode("ascii").strip() == "1"

        return Organizer.load(self, z, subpath)

    def save(self, z, subpath):
        """Save data from a zipped project file.

        z       -- zipped project file
        subpath -- path to its own storage within project file
        """
        if self.parameters:
            spkl = safeCPickleDumps(self.parameters)
            z.writestr(subpath + "parameters", spkl)
        if self.res:
            spkl = safeCPickleDumps((self.rw, self.res))
            z.writestr(subpath + "result", spkl)
        if self.snapshots:
            spkl = safeCPickleDumps((self.itemIndex, self.dataNameDict, self.snapshots))
            z.writestr(subpath + "steps", spkl)
        if self.hasMolecularMode():
            z.writestr(subpath + "molecular_mode", "1")
        if self.hasMagneticMode():
            z.writestr(subpath + "magnetic_mode", "1")
            if self.mpdf_normalized:
                z.writestr(subpath + "mpdf_normalized", "1")
        Organizer.save(self, z, subpath)
        return

    def stripped(self):
        """Make a copy stripped of all unpickleable data members.
        The copy should be suitable for pickling and has the
        following data members removed:
            controlCenter, lock, pauseEvent, thread

        returns reference to stripped copy
        """
        unpickleables = ("controlCenter", "lock", "pauseEvent", "thread")
        naked = self.copy()
        for a in unpickleables:
            if a in self.__dict__:
                delattr(naked, a)
        return naked

    def updateParameters(self):
        """Update parameters dictionary from active constraints.

        returns self.parameters
        """
        # create dictionary of parameters used in constraints
        cpars = {}
        for struc in self.strucs:
            for idx, par in struc.findParameters().items():
                if idx not in cpars:
                    cpars[idx] = par
        for dataset in self.datasets:
            for idx, par in dataset.findParameters().items():
                if idx not in cpars:
                    cpars[idx] = par
        # add new parameters
        for idx, par in cpars.items():
            if idx not in self.parameters:
                self.parameters[idx] = par
        # remove unused parameters
        unused = [idx for idx in self.parameters if idx not in cpars]
        for idx in unused:
            del self.parameters[idx]
        return self.parameters

    def applyParameters(self):
        """Evaluate all constrained variables using current
        parameters."""
        for struc in self.strucs:
            struc.applyParameters(self.parameters)
        for dataset in self.datasets:
            dataset.applyParameters(self.parameters)
        return

    def changeParameterIndex(self, oldidx, newidx):
        """Change a parameter index to a new value.

        This will replace all instances of one parameter name with
        another in the containing fit.
        """
        # Change the index in the current structure
        for struc in self.strucs:
            struc.changeParameterIndex(oldidx, newidx)
        for dataset in self.datasets:
            dataset.changeParameterIndex(oldidx, newidx)

        # Change the index if appears in linking equation initial values, e.g.
        # '=thisfitname:oldidx' -> '=thisfitname:newidx'
        fiteq = "=%s:%i" % (self.name, oldidx)
        newfiteq = "=%s:%i" % (self.name, newidx)

        from diffpy.pdfgui.control.pdfguicontrol import pdfguicontrol

        fits = pdfguicontrol().fits
        for fit in fits:
            parameters = fit.parameters
            for par in parameters.values():
                if par.initialStr() == fiteq:
                    par.setInitial(newfiteq)

        return

    def queue(self, enter=True):
        """Queue or dequeue self.

        enter -- True to queue, False to dequeue
        """
        if enter:
            if self.jobStatus == Fitting.VOID:
                self.__changeStatus(jobStatus=Fitting.QUEUED)
        else:
            if self.jobStatus == Fitting.QUEUED:
                self.__changeStatus(jobStatus=Fitting.VOID)

    def getServer(self):
        """Initialize the local CMI refinement context."""
        if self.fitStatus != Fitting.INITIALIZED:
            return

        self.cmiprofile = Profile()

        self.__changeStatus(fitStatus=Fitting.CONNECTED)

    def configure(self):
        """Configure fitting."""
        if self.fitStatus != Fitting.CONNECTED:
            return
        if not self.datasets:
            raise ControlValueError("No dataset is given for fitting")
        if not self.strucs:
            raise ControlValueError("No structure is given for fitting")

        # make sure parameters are initialized
        self.updateParameters()
        self.applyParameters()

        self.cmirecipe = FitRecipe()
        self._cmicontexts = []
        for didx, dataset in enumerate(self.datasets):
            context = self._configureCMIDataSet(didx, dataset)
            self._cmicontexts.append(context)
            self.cmirecipe.addContribution(context["contribution"])

        first_context = self._cmicontexts[0]
        self.cmiprofile = first_context["profile"]
        self.cmicontribution = first_context["contribution"]
        self.cmipdfgen = first_context["generators"][0]["generator"]

        for index, par in self.parameters.items():
            par.refined = None
            var_name = "var" + str(index)
            self.cmirecipe.newVar(var_name, par.initialValue())
            if par.fixed:
                self.cmirecipe.fix(var_name)

        for struc in self.strucs:
            struc.clearRefined()
            for key, var in struc.activeConstraints().items():
                self.cmiConstrain(key, var, struc=struc)

        for dataset in self.datasets:
            dataset.clearRefined()
            for key, var in dataset.constraints.items():
                self.cmiConstrain(key, var, dataset=dataset)

        self.cmirecipe.fithooks[0].verbose = 0

        # build name dict
        self.buildNameDict()

        self.__changeStatus(fitStatus=Fitting.CONFIGURED)
        return

    def resetStatus(self):
        """Reset status back to initialized."""
        self.snapshots = []
        self.step = 0
        # long
        # initialize cmi
        self.cmipdfgen = None
        self.cmiprofile = None
        self.cmicontribution = None
        self.cmirecipe = None
        self.cmiresults = None
        self._cmicontexts = []
        # end long
        if self.fitStatus == Fitting.INITIALIZED:
            return  # already reset

        # This status will mandate allocation of a new CMI recipe.
        self.__changeStatus(fitStatus=Fitting.INITIALIZED)

    def _newCMIPDFGenerator(self, name, dataset, pctype=None):
        """Create and configure a srfit PDF generator for dataset."""
        pctype = pctype or dataset.pctype
        if pctype == "PC":
            generator = PDFGenerator(name)
        elif pctype == "DPC":
            generator = DebyePDFGenerator(name)
        else:
            raise ControlValueError("Unknown PDF calculator type %r" % pctype)

        if dataset.stype == "X":
            pass
        elif dataset.stype == "N":
            generator.setScatteringType("N")
        else:
            raise ControlValueError("Unknown scattering type %r" % dataset.stype)

        generator.setQmax(dataset.qmax)
        generator.setQmin(dataset.qmin)
        generator.qdamp.value = dataset.qdamp
        generator.qbroad.value = dataset.qbroad
        return generator

    def _configureCMIPhaseGenerator(self, generator, struc, apply_pair_selection=True, apply_sharpness=True):
        """Apply phase-specific PDFgui options to a srfit PDF generator."""
        generator.delta1.value = struc.getvar("delta1")
        generator.delta2.value = struc.getvar("delta2")
        calculator = generator._calc
        if struc.getvar("spdiameter"):
            calculator.addEnvelope("sphericalshape")
            calculator.spdiameter = struc.getvar("spdiameter")
        if struc.getvar("stepcut"):
            calculator.addEnvelope("stepcut")
            calculator.stepcut = struc.getvar("stepcut")
        sharp_model = None
        if apply_sharpness:
            sharp_model = apply_pdffit_sharpness(calculator, struc, force="sratio" in struc.constraints)
        if sharp_model is not None:
            self._bindCMISharpPeakWidthParameters(generator, sharp_model)
            generator.addParameter(ParameterAdapter("sratio", sharp_model, attr="sratio"))
        if apply_pair_selection:
            struc.applyCMIPairSelection(calculator)
        return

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

    def _moleculeStructure(self, struc, uiso):
        """Return selected molecule atoms as an isolated structure copy."""
        return moleculeStructure(struc, uiso)

    def _bindCMISharpPeakWidthParameters(self, generator, sharp_model):
        """Bind srfit peak-width parameters after installing sharp model."""
        for name in ("delta1", "delta2", "qbroad"):
            generator.removeParameter(getattr(generator, name))
            generator.addParameter(ParameterAdapter(name, sharp_model.base, attr=name))
        return

    def _configureCMIDataSet(self, didx, dataset):
        """Build the CMI contribution for one PDFgui dataset."""
        profile = Profile()
        parser = PDFParser()
        parser.parseString(dataset.writeResampledObsStr())
        profile.loadParsedData(parser)
        profile.setCalculationRange(xmin=dataset.fitrmin, xmax=dataset.fitrmax, dx=dataset.fitrstep)

        contribution = FitContribution("cmicontribution_%i" % didx)
        contribution.setProfile(profile, xname="r")
        contribution.newParameter("scale", dataset.dscale)

        generators = []
        equation_terms = []
        for sidx, struc in enumerate(self.strucs):
            scale_name = "pscale_%i" % sidx
            contribution.newParameter(scale_name, struc.getvar("pscale"))
            phase_scale = getattr(contribution, scale_name)
            if self.hasMagneticMode():
                magnetic_pdf_parameters = struc.magnetic_pdf_parameters
                (
                    magnetic_calculator,
                    magnetic_structure,
                    magnetic_initial_spins,
                    magnetic_pdf_normalized,
                ) = create_mpdf_model(
                    struc.magnetic_source,
                    dataset.fitrmin,
                    dataset.fitrmax,
                    dataset.fitrstep,
                    normalized=uses_normalized_mpdf(dataset),
                    qmin=dataset.qmin,
                    qmax=dataset.qmax,
                    qdamp=dataset.qdamp,
                    magnetic_ions=struc.magnetic_ions,
                    magnetic_atoms=struc.magnetic_atoms,
                    kvector=struc.magneticKVectorToModel(
                        tuple(struc.getvar(key) for key in MAGNETIC_K_COMPONENTS)
                    ),
                    phase=struc,
                )
                function_name = "mpdf_%i_%i" % (didx, sidx)
                parameter_names = {
                    key: "%s_%s_%i_%i" % (key, "mag", didx, sidx)
                    for key in MAGNETIC_FIT_PARAMETERS
                }
                parameter_names.update({
                    key: f"{name}_mag_{didx}_{sidx}"
                    for key, name in LATTICE_VARIABLES.items()
                })
                moment_keys = [
                    key for key in struc.activeConstraints()
                    if magnetic_moment_variable(key) is not None
                ]
                for key in moment_keys:
                    row, axis = magnetic_moment_variable(key)
                    parameter_names[key] = f"moment_{row}_{axis}_{didx}_{sidx}"
                magnetic_pdf = magnetic_fit_function(
                    magnetic_calculator,
                    magnetic_initial_spins,
                    magnetic_pdf_normalized,
                    struc,
                    moment_keys,
                )
                function_args = list(parameter_names.values())
                contribution.registerFunction(
                    magnetic_pdf,
                    name=function_name,
                    argnames=function_args + ["r"],
                )
                initial_values = dict(magnetic_pdf_parameters)
                parent_kvector = struc.magneticKVectorToParent(
                    get_magnetic_kvector(magnetic_structure)
                )
                initial_values.update(zip(MAGNETIC_K_COMPONENTS, parent_kvector))
                initial_values.update(zip(LATTICE_VARIABLES, struc.getAtomicLattice().abcABG()))
                initial_values.update((key, struc.getvar(key)) for key in moment_keys)
                for key, parameter_name in parameter_names.items():
                    contribution.get(parameter_name).value = initial_values[key]
                equation_terms.append(
                    "%s * %s(%s, r)"
                    % (scale_name, function_name, ", ".join(function_args))
                )
                generators.append(
                    {
                        "structure": struc,
                        "generator": None,
                        "phase_scale": phase_scale,
                        "atom_map": [],
                        "magnetic_pdf_calculator": magnetic_calculator,
                        "magnetic_pdf_structure": magnetic_structure,
                        "magnetic_pdf_initial_spins": magnetic_initial_spins,
                        "magnetic_pdf_normalized": magnetic_pdf_normalized,
                        "magnetic_pdf_parameters": {
                            key: contribution.get(parameter_name)
                            for key, parameter_name in parameter_names.items()
                        },
                    }
                )
            elif struc.hasMolecularMode():
                molecular_term, molecular_generators = self._configureCMIMolecularPDFPhase(
                    didx, sidx, dataset, struc, contribution, phase_scale
                )
                equation_terms.append("%s * (%s)" % (scale_name, molecular_term))
                generators.extend(molecular_generators)
            else:
                generator = self._newCMIPDFGenerator("cmipdfgen_%i_%i" % (didx, sidx), dataset)
                generator.setStructure(struc)
                self._configureCMIPhaseGenerator(generator, struc)
                contribution.addProfileGenerator(generator)
                equation_terms.append("%s * %s" % (scale_name, generator.name))
                generators.append(
                    {
                        "structure": struc,
                        "generator": generator,
                        "phase_scale": phase_scale,
                        "atom_map": list(range(len(struc))),
                    }
                )

        contribution.setEquation("scale * (%s)" % " + ".join(equation_terms))
        return {
            "dataset": dataset,
            "profile": profile,
            "contribution": contribution,
            "generators": generators,
        }

    def _configureCMIMolecularPDFPhase(self, didx, sidx, dataset, struc, contribution, phase_scale):
        """Build Gm + Gc - Gmprime generators for one molecular phase."""
        selected_indices = struc.getMoleculeAtomIndices()
        molecule_intra, molecule_indices = self._moleculeStructure(struc, struc.getvar("uintra"))
        crystal_inter = self._structureWithSelectedIsotropicU(struc, struc.getvar("uinter"), selected_indices)
        molecule_inter, _ = self._moleculeStructure(struc, struc.getvar("uinter"))
        # Gm/Gmprime are isolated molecules; Gc is the periodic crystal term.
        specs = [
            ("gm", "DPC", molecule_intra, molecule_indices),
            ("gc", "PC", crystal_inter, list(range(len(struc)))),
            ("gmp", "DPC", molecule_inter, molecule_indices),
        ]
        generator_contexts = []
        term_names = {}
        for role, pctype, phase, atom_map in specs:
            generator = self._newCMIPDFGenerator("cmipdfgen_%i_%i_%s" % (didx, sidx, role), dataset, pctype=pctype)
            generator.setStructure(phase)
            self._configureCMIPhaseGenerator(
                generator,
                struc,
                apply_pair_selection=False,
                apply_sharpness=False,
            )
            contribution.addProfileGenerator(generator)
            term_names[role] = generator.name
            generator_contexts.append(
                {
                    "structure": struc,
                    "generator": generator,
                    "phase_scale": phase_scale,
                    "atom_map": atom_map,
                    "molecular_role": role,
                }
            )
        return "%s + %s - %s" % (term_names["gm"], term_names["gc"], term_names["gmp"]), generator_contexts

    def run(self):
        """Function to be run in daemon thread."""
        # Begin
        self.__changeStatus(jobStatus=Fitting.RUNNING)
        try:
            for calc in self.calcs:
                calc.start()

            while not self.stopped and self.datasets:
                if not self.paused:
                    # quick check to make sure status is right
                    # will do nothing if status is CONFIGURED
                    self.getServer()
                    self.configure()

                    # if self.refine_step return True, fitting is finished
                    if self.refine_step():
                        break
                else:
                    # Wait on an event, pause for a while
                    self.__changeStatus(jobStatus=Fitting.PAUSED)
                    self.pauseEvent.wait()

                    # Recover from pause now
                    self.__changeStatus(jobStatus=Fitting.RUNNING)

        finally:
            # whatever happened, resource should be released.
            self._release()

            # job status should be changed because of thread exit
            self.__changeStatus(jobStatus=Fitting.VOID)
        return

    def _configureBondCalculation(self, struc):
        """Prepare structure for bond angle or bond length calculation.

        struc   -- instance of PDFStructure

        No return value.
        """
        # struc can be handle to FitStructure.initial
        # let's make sure it is synchronized with current parameters
        self.applyParameters()
        return

    def _appendCMIOutput(self, text):
        """Append text to the CMI output buffer consumed by the GUI."""
        if self.cmiresults is None:
            self.cmiresults = ""
        self.cmiresults += text
        if not self.cmiresults.endswith("\n"):
            self.cmiresults += "\n"

    def _formatBondAtom(self, atom, index):
        """Return atom label used in bond calculation output."""
        return "%s (#%i)" % (atom.element, index)

    def _formatBondLengthLine(self, atom_i, index_i, atom_j, index_j, value):
        """Return one legacy-style bond length output line."""
        return "   %-10s -   %-10s =   %.6g A" % (
            self._formatBondAtom(atom_i, index_i),
            self._formatBondAtom(atom_j, index_j),
            value,
        )

    def _formatBondAngleLine(self, atom_i, index_i, atom_j, index_j, atom_k, index_k, value):
        """Return one legacy-style bond angle output line."""
        return "   %-10s -   %-10s -   %-10s =   %.6g degrees" % (
            self._formatBondAtom(atom_i, index_i),
            self._formatBondAtom(atom_j, index_j),
            self._formatBondAtom(atom_k, index_k),
            value,
        )

    def _formatBondPairType(self, atomtype):
        """Return atom type label used in legacy bond headers."""
        return "All" if atomtype.upper() == "ALL" else atomtype

    def _matchesBondType(self, atom, atomtype):
        """Return True when atom matches a requested bond type."""
        return atomtype.upper() == "ALL" or atom.element == atomtype

    def outputBondAngle(self, struc, i, j, k):
        """Output bond angle defined by atoms i, j, k. The angle is
        calculated using the shortest lengths ji and jk with respect to
        periodic boundary conditions.

        struc   -- instance of PDFStructure
        i, j, k -- atom indices starting at 1

        No return value.  The result should be automatically added to
        the Output Window, because all server output is sent there.

        Raise ControlValueError for invalid indices i, j, k.
        """
        try:
            self._configureBondCalculation(struc)
            value = struc.angle(i - 1, j - 1, k - 1)
            atoms = (struc[i - 1], struc[j - 1], struc[k - 1])
            self._appendCMIOutput(
                "\n".join(
                    [
                        self.BOND_ANGLE_HEADER,
                        "Bond angle for current phase :",
                        self._formatBondAngleLine(atoms[0], i, atoms[1], j, atoms[2], k, value),
                    ]
                )
                + "\n"
            )
        except (IndexError, ValueError) as error:
            raise ControlValueError(str(error))
        except getEngineExceptions() as error:
            gui = self.controlCenter.gui
            handleEngineException(error, gui)
        return

    def outputBondLengthAtoms(self, struc, i, j):
        """Output shortest bond between atoms i, j. Periodic boundary
        conditions are applied to find the shortest bond.

        struc   -- instance of PDFStructure
        i, j    -- atom indices starting at 1

        No return value.  The result should be automatically added to
        the Output Window, because all server output is sent there.

        Raise ControlValueError for invalid indices i, j.
        """
        try:
            self._configureBondCalculation(struc)
            value = struc.distance(i - 1, j - 1)
            atoms = (struc[i - 1], struc[j - 1])
            self._appendCMIOutput(
                "\n".join(
                    [
                        self.BOND_LENGTH_HEADER,
                        "Bond length for current phase :",
                        self._formatBondLengthLine(atoms[0], i, atoms[1], j, value),
                    ]
                )
                + "\n"
            )
        except (IndexError, ValueError) as error:
            raise ControlValueError(str(error))
        except getEngineExceptions() as error:
            gui = self.controlCenter.gui
            handleEngineException(error, gui)
        return

    def outputBondLengthTypes(self, struc, a1, a2, lb, ub):
        """Output all a1-a2 bond lengths within specified range.

        struc  -- instance of PDFStructure
        a1     -- symbol of the first element in pair or "ALL"
        a2     -- symbol of the second element in pair or "ALL"
        lb     -- lower bond length boundary
        ub     -- upper bond length boundary

        No return value.  The result should be automatically added to
        the Output Window, because all server output is sent there.

        Raise ControlValueError for invalid element symbols.
        """
        try:
            self._configureBondCalculation(struc)
            a1 = a1.strip()
            a2 = a2.strip()
            lines = [
                self.BOND_LENGTH_HEADER,
                "(%s,%s) bond lengths in [%.6gA,%.6gA] for current phase :"
                % (self._formatBondPairType(a1), self._formatBondPairType(a2), lb, ub),
            ]
            for i, atom_i in enumerate(struc):
                if not self._matchesBondType(atom_i, a1):
                    continue
                for j, atom_j in enumerate(struc):
                    if not self._matchesBondType(atom_j, a2):
                        continue
                    value = struc.distance(i, j)
                    if lb <= value <= ub:
                        lines.append(self._formatBondLengthLine(atom_i, i + 1, atom_j, j + 1, value))
            if len(lines) == 2:
                lines.append("  no matching pairs")
            self._appendCMIOutput("\n".join(lines) + "\n")
        except ValueError as error:
            raise ControlValueError(str(error))
        except getEngineExceptions() as error:
            gui = self.controlCenter.gui
            handleEngineException(error, gui)
        return

    def pause(self, bPause=None):
        """Pause ( self, bPause = None ) --> pause a fitting process.

        bPause -- True to pause, False to restart. If None, it will figure out
                by itself.
        """
        if bPause is None:
            bPause = self.jobStatus == Fitting.RUNNING

        if bPause:
            self.paused = True
        else:
            self.paused = False
            self.pauseEvent.set()

    def start(self):
        """Start fitting."""
        # check if paused
        if self.jobStatus == Fitting.PAUSED:
            self.pause(False)
            return

        # clean up control variable
        self.stopped = False
        self.paused = False
        self.resetStatus()

        # Restart fitting require another thread instance.
        self.thread = Fitting.Worker(self)
        self.thread.start()

    def stop(self):
        """Stop the fitting."""
        self.stopped = True

        # wake up daemon thread if it is paused
        if self.jobStatus == Fitting.PAUSED:
            self.pause(False)

    def isThreadRunning(self):
        """Check if fitting thread is running.

        return: True if running, False otherwise
        """
        return self.thread is not None and self.thread.is_alive()

    def join(self):
        """Wait for current fitting to finish."""
        if self.thread:
            self.thread.join()
            self.thread = None

    def close(self, force=False):
        """Close up the fitting in order to exit.

        force -- if force to exit
        """
        if force:
            if self.isThreadRunning():
                self.stop()
                # NOTE: Not waiting for thread to stop. There's no graceful
                #      way while user choose to stop forcefully
        else:
            if self.isThreadRunning():
                raise ControlStatusError("Fitting: Fitting %s is still running" % self.name)
            if self.thread is not None:
                self.thread.join()

    def buildNameDict(self):
        """Build up a data name dictionary, which will map data name to
        a unique index.

        The private dataNameDict has such structure:
        { 'd_data1':{'Gobs':12, 'Gcalc':11, ....},
          'd_data2':{'Gobs':10, 'Gcalc':9, ....},
          ...
          'p_ph1':{'lat(1)':1,'lat(2)':2, .....},
          'p_ph1':{'lat(1)':3,'lat(2)':4, .....},
          ...
          'f_fit':{'rw':100, 1:101, 2:102}
        }

        The value of each sub-dict is the corresponding index of this data
        item in the snapshot.
        The prefix d_ p_ f_ make dataset,struc,fitname unique within the
        shared name space of dictionary
        """
        self.itemIndex = 0
        dataNameDict = {}

        # dataNameDict for datasets
        for dataset in self.datasets:
            id = dataset._getStrId()
            dataNameDict[id] = {}
            for itemName in list(dataset.constraints.keys()) + ["Gcalc", "crw"]:
                dataNameDict[id][itemName] = self.itemIndex
                self.itemIndex += 1

        # dataNameDict for strucs
        for struc in self.strucs:
            id = struc._getStrId()
            dataNameDict[id] = {}
            for itemName in struc.activeConstraints():
                dataNameDict[id][itemName] = self.itemIndex
                self.itemIndex += 1

        # dataNameDict for self
        id = self._getStrId()
        dataNameDict[id] = {}
        dataNameDict[id]["rw"] = self.itemIndex
        self.itemIndex += 1
        for parameter in self.parameters.keys():
            dataNameDict[id][parameter] = self.itemIndex
            self.itemIndex += 1

        # assign to self
        self.dataNameDict = dataNameDict

    def appendStep(self):
        """After a refinement step is done, append all data from self to
        the historical storage, i.e., self.snapshots.
        """
        # self.itemIndex should store total number of items
        snapshot = [None] * self.itemIndex

        # update datasets
        for dataset in self.datasets:
            id = dataset._getStrId()
            # use nameDict for current dataset
            nameDict = self.dataNameDict[id]
            # get values for constrained variables
            for name in dataset.constraints.keys():
                snapshot[nameDict[name]] = dataset.refined.get(name, dataset.getvar(name))

            snapshot[nameDict["Gcalc"]] = dataset.Gcalc
            snapshot[nameDict["crw"]] = dataset.crw

        # update strucs
        for struc in self.strucs:
            id = struc._getStrId()
            # use nameDict for current struc
            nameDict = self.dataNameDict[id]
            # get values for constrained variables
            for name in struc.activeConstraints():
                if struc.refined is None:
                    snapshot[nameDict[name]] = struc.getvar(name)
                else:
                    snapshot[nameDict[name]] = struc.refined.getvar(name)

        # update global data
        id = self._getStrId()
        nameDict = self.dataNameDict[id]
        snapshot[nameDict["rw"]] = self.rw
        for parameter in self.parameters.keys():
            snapshot[nameDict[parameter]] = self.parameters[parameter].refined

        self.snapshots.append(snapshot)

    def _recipeParameterValue(self, idx):
        """Return the current numeric value of recipe parameter idx."""
        return getattr(self.cmirecipe, "var" + str(idx)).value

    def _refinedParameterValues(self):
        """Return parameter values after the current CMI refinement step."""
        parvalues = {}
        for idx, par in self.parameters.items():
            value = self._recipeParameterValue(idx)
            par.refined = value
            parvalues[idx] = value
        return parvalues

    def _updateDataSetFromCMI(self, context, parvalues):
        """Populate dataset result arrays and refined values from srfit."""
        dataset = context["dataset"]
        profile = context["profile"]
        rcalc = list(profile.x)
        ycalc = list(profile.ycalc)
        yobs = list(profile.y)
        diff = [yo - yc for yo, yc in zip(yobs, ycalc)]
        denom = sum(yo * yo for yo in yobs) or 1.0
        running = []
        accum = 0.0
        for value in diff:
            accum += value * value
            running.append((accum / denom) ** 0.5)

        dataset.rcalc = rcalc
        dataset.Gcalc = ycalc
        dataset.dGcalc = diff
        dataset.Gtrunc = yobs
        dataset.dGtrunc = list(profile.dy)
        dataset.crw = running
        first_generator = context["generators"][0]["generator"]
        dataset.refined["qdamp"] = dataset.qdamp if first_generator is None else first_generator.qdamp.value
        dataset.refined["qbroad"] = dataset.qbroad if first_generator is None else first_generator.qbroad.value
        dataset.refined["dscale"] = context["contribution"].scale.value
        for name, constraint in dataset.constraints.items():
            dataset.refined[name] = constraint.evalFormula(parvalues)
        residual = sum(value * value for value in diff)
        normalizer = sum(value * value for value in yobs) or 1.0
        return residual, normalizer

    def _updateStructuresFromCMI(self, parvalues):
        """Populate refined structure copies using refined parameters."""
        for struc in self.strucs:
            refined = struc.initial.copy()
            for name, constraint in struc.activeConstraints().items():
                refined.setvar(name, constraint.evalFormula(parvalues))
            struc.refined = refined
        return

    def _formatCMIResults(self, fitresults=None):
        """Return a printable CMI fit summary."""
        try:
            fitresults = fitresults or FitResults(self.cmirecipe)
            return self._formatCMIVariables(str(fitresults))
        except (IndexError, ValueError):
            lines = ["FitResults summary unavailable for this CMI recipe.", "Refined parameters:"]
            for idx in sorted(self.parameters):
                par = self.parameters[idx]
                lines.append("  %s = %s" % (idx, par.refined))
            return "\n".join(lines) + "\n"

    @staticmethod
    def _formatCMIVariables(text):
        """Sort and format varN lines while preserving other output."""
        varline = re.compile(
            r"^(var(\d+))\s+"
            r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)"
            r"(\s+\+/-\s+)"
            r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)(.*)$"
        )
        lines = text.splitlines()
        sorted_lines = []
        block = []

        def flushBlock():
            if block:
                sorted_lines.extend(line for _, line in sorted(block))
                del block[:]

        for line in lines:
            match = varline.match(line)
            if match:
                name, idx, value, plusminus, uncertainty, suffix = match.groups()
                formatted = "%-6s %s%s%s%s" % (
                    name,
                    Fitting._formatCMINumber(value),
                    plusminus,
                    Fitting._formatCMINumber(uncertainty),
                    suffix,
                )
                block.append((int(idx), formatted))
            else:
                flushBlock()
                sorted_lines.append(line)
        flushBlock()

        newline = "\n" if text.endswith("\n") else ""
        return "\n".join(sorted_lines) + newline

    @staticmethod
    def _formatCMINumber(value):
        """Format CMI output numbers without scientific notation."""
        return "%.8f" % float(value)

    @staticmethod
    def _formatResultNumber(value, precision=8):
        """Format Results-tab numbers without scientific notation."""
        text = ("%.*f" % (precision, float(value))).rstrip("0").rstrip(".")
        return text if text and text != "-0" else "0"

    def _formatResultSummary(self, fitresults=None):
        """Return a concise PDFgui result summary for the Results tab."""
        fitresults = fitresults or self._fitResults()
        lines = [
            "CMI REFINEMENT RESULTS",
            "",
            "PHASES",
            "------------------------------------------------------------------------------",
        ]
        lines.extend(self._formatPhaseResults(fitresults))
        lines.extend(["", "DATA SETS", "------------------------------------------------------------------------------"])
        lines.extend(self._formatDataSetResults())
        phase_content = self._formatRelativePhaseContent()
        if phase_content:
            lines.extend(["", "RELATIVE PHASE CONTENT", "------------------------------------------------------------------------------"])
            lines.extend(phase_content)
        lines.extend(["", "PARAMETERS", "------------------------------------------------------------------------------"])
        lines.extend(self._formatParameterResults(fitresults))
        lines.extend(["", "REFINEMENT", "------------------------------------------------------------------------------"])
        lines.extend(self._formatRefinementResults(fitresults))
        return "\n".join(lines) + "\n"

    def _formatPhaseResults(self, fitresults=None):
        """Return phase-specific result summary lines."""
        uncertainties = self._parameterUncertainties(fitresults)
        lines = []
        for idx, struc in enumerate(self.strucs, start=1):
            refined = struc.refined or struc.initial
            lines.append("Phase %i : %s" % (idx, struc.name))
            lines.append("  Scale factor       : %s" % self._formatCMINumber(refined.getvar("pscale")))
            if self.hasMagneticMode() and hasattr(refined, "magnetic_pdf_parameters"):
                umagiso = self._formatValueWithUncertainty(
                    refined.getvar("umagiso"),
                    self._constraintUncertainty(struc.constraints.get("umagiso"), uncertainties),
                )
                lines.append("  umagiso (Å²)       : %s" % umagiso)
            lines.append("  Particle diameter  : %s" % self._formatApplied(refined.getvar("spdiameter")))
            lines.append("  Step cutoff        : %s" % self._formatApplied(refined.getvar("stepcut")))
            lines.append(
                "  delta1 / delta2    : %s / %s"
                % (self._formatCMINumber(refined.getvar("delta1")), self._formatCMINumber(refined.getvar("delta2")))
            )
            lines.append(
                "  sratio / rcut      : %s / %s"
                % (self._formatCMINumber(refined.getvar("sratio")), self._formatCMINumber(refined.getvar("rcut")))
            )
            if struc.hasMolecularMode():
                lines.append("  Molecular PDF      : enabled")
                lines.append("  Molecule atoms     : %s" % struc.getMoleculeAtoms())
                lines.append(
                    "  Uintra / Uinter    : %s / %s"
                    % (self._formatCMINumber(refined.getvar("uintra")), self._formatCMINumber(refined.getvar("uinter")))
                )
            lattice = struc.getAtomicLattice(refined.lattice)
            latpars = [
                self._formatValueWithUncertainty(
                    value,
                    self._constraintUncertainty(struc.constraints.get("lat(%i)" % i), uncertainties),
                )
                for i, value in enumerate((lattice.a, lattice.b, lattice.c), start=1)
            ]
            angles = [self._formatResultNumber(value, 5) for value in (lattice.alpha, lattice.beta, lattice.gamma)]
            lines.append("  %-18s : %s    %s    %s" % tuple(["Lattice parameters"] + latpars))
            lines.append("  %-18s : %s    %s    %s" % tuple(["        & angles"] + angles))
            position_label = "Atom positions in the magnetic cell and occupancies" if struc.mcif_parent_basis else "Atom positions and occupancies"
            lines.append(f"  {position_label}:")
            for atom in refined:
                lines.append(
                    "    %-4s %s %s %s %s"
                    % (
                        atom.element,
                        self._formatCMINumber(atom.xyz[0]),
                        self._formatCMINumber(atom.xyz[1]),
                        self._formatCMINumber(atom.xyz[2]),
                        self._formatCMINumber(atom.occupancy),
                    )
                )
            lines.append("  Temperature factors:")
            for atom in refined:
                lines.append(
                    "    %-4s %s %s %s"
                    % (
                        atom.element,
                        self._formatCMINumber(atom.U[0, 0]),
                        self._formatCMINumber(atom.U[1, 1]),
                        self._formatCMINumber(atom.U[2, 2]),
                    )
                )
            if idx != len(self.strucs):
                lines.append("")
        return lines

    def _formatDataSetResults(self):
        """Return dataset-specific result summary lines."""
        lines = []
        for idx, dataset in enumerate(self.datasets, start=1):
            lines.append("Data set %i : %s" % (idx, dataset.name))
            lines.append(
                "  Data range         : %s to %s"
                % (self._formatOptionalNumber(dataset.rmin), self._formatOptionalNumber(dataset.rmax))
            )
            lines.append(
                "  Fit range          : %s to %s"
                % (self._formatOptionalNumber(dataset.fitrmin), self._formatOptionalNumber(dataset.fitrmax))
            )
            if dataset.rcalc:
                lines.append(
                    "  Calculated range   : %s to %s (%i points)"
                    % (
                        self._formatCMINumber(dataset.rcalc[0]),
                        self._formatCMINumber(dataset.rcalc[-1]),
                        len(dataset.rcalc),
                    )
                )
            if dataset.crw:
                lines.append("  Rw                 : %s" % self._formatCMINumber(dataset.crw[-1]))
            lines.append("  Radiation          : %s" % ("X-ray" if dataset.stype == "X" else "Neutron"))
            lines.append("  Calculator         : %s" % ("PDF" if dataset.pctype == "PC" else "DebyePDF"))
            lines.append("  %-18s : %s" % ("qmin", self._formatCMINumber(dataset.qmin)))
            lines.append("  %-18s : %s" % ("qmax", self._formatCMINumber(dataset.qmax)))
            lines.append("  %-18s : %s" % ("qdamp", self._formatCMINumber(dataset.refined.get("qdamp", dataset.qdamp))))
            lines.append("  %-18s : %s" % ("qbroad", self._formatCMINumber(dataset.refined.get("qbroad", dataset.qbroad))))
            lines.append("  %-18s : %s" % ("scale factor", self._formatCMINumber(dataset.refined.get("dscale", dataset.dscale))))
            lines.append("  Selected pairs:")
            for sidx, struc in enumerate(self.strucs, start=1):
                lines.append("    Phase %i : %s" % (sidx, struc.getSelectedPairs()))
            if idx != len(self.datasets):
                lines.append("")
        return lines

    def _formatRelativePhaseContent(self):
        """Return relative phase content lines for PC fits."""
        if len(self.strucs) < 2 or any(dataset.pctype != "PC" for dataset in self.datasets):
            return []

        atom_weights = []
        unit_cell_weights = []
        mass_weights = []
        for idx, struc in enumerate(self.strucs):
            refined = struc.refined or struc.initial
            phase_scale = max(self._phaseScale(idx, refined), 0.0)
            natoms = sum(atom.occupancy for atom in refined) or 1.0
            phase_mass = self._phaseMass(refined)
            if phase_mass is None:
                return []
            atom_weights.append(phase_scale)
            unit_cell_weights.append(phase_scale / natoms)
            mass_weights.append(phase_scale * phase_mass / natoms)

        atom_ratios = self._normalizeWeights(atom_weights)
        unit_cell_ratios = self._normalizeWeights(unit_cell_weights)
        mass_ratios = self._normalizeWeights(mass_weights)
        if atom_ratios is None or unit_cell_ratios is None or mass_ratios is None:
            return []

        lines = ["          atoms        unit cells   mass"]
        for idx, ratios in enumerate(zip(atom_ratios, unit_cell_ratios, mass_ratios), start=1):
            lines.append(
                "Phase %-3i: %-12s %-12s %s"
                % tuple([idx] + [self._formatCMINumber(value) for value in ratios])
            )
        return lines

    def _phaseScale(self, sidx, refined):
        """Return the current phase scale for structure index sidx."""
        for context in self._cmicontexts:
            if sidx < len(context["generators"]):
                return float(context["generators"][sidx]["phase_scale"].value)
        return refined.getvar("pscale")

    def _phaseMass(self, struc):
        """Return total occupied atomic mass for a phase."""
        mass = 0.0
        for atom in struc:
            try:
                element_mass = atomic_mass(atom.element)
            except KeyError:
                return None
            mass += element_mass * atom.occupancy
        return mass

    @staticmethod
    def _normalizeWeights(weights):
        """Normalize positive weights, or return None when not possible."""
        total = sum(weights)
        if total <= 0.0:
            return None
        return [value / total for value in weights]

    def _formatParameterResults(self, fitresults=None):
        """Return parameter result summary lines."""
        uncertainties = self._parameterUncertainties(fitresults)
        nfixed = sum(1 for par in self.parameters.values() if par.fixed)
        nrefined = len(self.parameters) - nfixed
        nconstraints = sum(len(struc.activeConstraints()) for struc in self.strucs)
        nconstraints += sum(len(dataset.constraints) for dataset in self.datasets)
        lines = [
            "Constraints          : %i" % nconstraints,
            "Refined parameters   : %i" % nrefined,
            "Fixed parameters     : %i" % nfixed,
            "",
            "Refinement parameters:",
        ]
        if not self.parameters:
            lines.append("  none")
            return lines
        entries = []
        for idx in sorted(self.parameters):
            par = self.parameters[idx]
            value = par.refined if par.refined is not None else par.initialValue()
            fixed = " (fixed)" if par.fixed else ""
            uncertainty = self._formatUncertainty(uncertainties.get(idx))
            entries.append("%i: %s (%s)%s" % (idx, self._formatResultNumber(value, 6), uncertainty, fixed))
        for i in range(0, len(entries), 3):
            lines.append("  " + "".join("%-28s" % entry for entry in entries[i : i + 3]).rstrip())
        return lines

    def _parameterLabels(self):
        """Return a parameter-index to PDFgui variable label mapping."""
        labels = {}
        for sidx, struc in enumerate(self.strucs, start=1):
            for var, constraint in struc.activeConstraints().items():
                for pidx in self._parameterIndexesInFormula(constraint.formula):
                    labels.setdefault(pidx, "Phase %i %s" % (sidx, var))
        for didx, dataset in enumerate(self.datasets, start=1):
            for var, constraint in dataset.constraints.items():
                for pidx in self._parameterIndexesInFormula(constraint.formula):
                    labels.setdefault(pidx, "Data set %i %s" % (didx, var))
        return labels

    @staticmethod
    def _parameterIndexesInFormula(formula):
        """Return sorted parameter indexes from a PDFgui constraint formula."""
        return sorted(set(int(idx) for idx in re.findall(r"@(\d+)\b", formula)))

    def _formatRefinementResults(self, fitresults=None):
        """Return final refinement summary lines."""
        reduced_chi2 = getattr(fitresults, "rchi2", None)
        reduced_chi2 = self._formatCMINumber(reduced_chi2) if reduced_chi2 is not None else "not available"
        return [
            "Reduced Chi2         : %s" % reduced_chi2,
            "Rw                   : %s" % self._formatCMINumber(self.rw),
        ]

    def _fitResults(self):
        """Return FitResults for the current recipe, or None when unavailable."""
        try:
            return FitResults(self.cmirecipe)
        except (IndexError, ValueError):
            return None

    def _parameterUncertainties(self, fitresults):
        """Return parameter-index to uncertainty mapping from FitResults."""
        if fitresults is None:
            return {}
        rv = {}
        for name, uncertainty in zip(getattr(fitresults, "varnames", []), getattr(fitresults, "varunc", [])):
            match = re.match(r"var(\d+)$", name)
            if match:
                rv[int(match.group(1))] = float(uncertainty)
        return rv

    def _constraintUncertainty(self, constraint, uncertainties):
        """Return uncertainty for a single-parameter constraint."""
        if constraint is None:
            return None
        indexes = self._parameterIndexesInFormula(constraint.formula)
        if len(indexes) != 1:
            return None
        return uncertainties.get(indexes[0])

    def _formatValueWithUncertainty(self, value, uncertainty):
        """Format compact value with optional uncertainty."""
        text = self._formatResultNumber(value, 5)
        if uncertainty is None:
            return text
        return "%s (%s)" % (text, self._formatUncertainty(uncertainty))

    def _formatUncertainty(self, uncertainty):
        """Format compact uncertainty for Results tab."""
        if uncertainty is None:
            return "n/a"
        return self._formatResultNumber(uncertainty, 4)

    def _formatApplied(self, value):
        """Format an optional phase option."""
        return self._formatCMINumber(value) if value else "not applied"

    def _formatOptionalNumber(self, value):
        """Format a number or an unavailable value."""
        return self._formatCMINumber(value) if value is not None else "not available"

    def refine_step(self):
        """Run a single step of the fit.

        return value: True if refinement is finished, otherwise False
        """
        if self.fitStatus == Fitting.DONE:
            # do nothing but return finished
            return True

        fit_magnetic_lattice = self.hasMagneticMode() and any(
            LATTICE_VARIABLES.keys() & struc.constraints.keys() for struc in self.strucs
        )
        if len(self.cmirecipe.values) and fit_magnetic_lattice:
            # mPDF bins pair distances. The default finite difference is too
            # small to move a pair between bins for many lattice parameters.
            values, _ = leastsq(self.cmirecipe.residual, self.cmirecipe.values, epsfcn=1e-5)
            self.cmirecipe.residual(values)
        elif len(self.cmirecipe.values):
            leastsq(self.cmirecipe.residual, self.cmirecipe.values)
        else:
            self.cmirecipe.residual(self.cmirecipe.values)

        parvalues = self._refinedParameterValues()
        residual = 0.0
        normalizer = 0.0
        for context in self._cmicontexts:
            ds_residual, ds_normalizer = self._updateDataSetFromCMI(context, parvalues)
            residual += ds_residual
            normalizer += ds_normalizer
        self.rw = (residual / (normalizer or 1.0)) ** 0.5
        self._updateStructuresFromCMI(parvalues)

        self.step += 1
        self.appendStep()

        # update plots and structure renderer
        gui = self.controlCenter.gui
        if gui:
            gui.postEvent(gui.OUTPUT, None)
            gui.postEvent(gui.PLOTNOW, self)

        fitresults = self._fitResults()
        self.cmiresults = "\n=============================== CMI RESULTS ==================================\n"
        self.cmiresults += self._formatCMIResults(fitresults)
        self.cmiresults += "============================ END OF CMI RESULTS ==============================\n\n"
        self.res = "* %s\n\n%s" % (time.ctime(), self._formatResultSummary(fitresults))
        self.__changeStatus(fitStatus=Fitting.DONE)

        return True

    def getYNames(self):
        """Get names of data item which can be plotted as y.

        returns a name str list
        """
        names = list(self.parameters.keys())
        names.append("rw")
        return names

    def getXNames(self):
        """Get names of data item which can be plotted as x.

        returns a name str list
        """
        return []

    def getData(self, name, step=-1):
        """Get self's data member.

        name -- data item name
        step -- step info, it can be:
                (1) a number ( -1 means latest step ): for single step
                (2) a list of numbers: for multiple steps
                (3) None: for all steps

        returns data object, be it a single number, a list, or a list of list
        """
        # FIXME: for next plot interface, we need find how many steps the
        # plotter is requiring for and make exact same number of copies of
        # data by name
        data = self.getMetaData(name)
        if data is not None:
            return data

        return self._getData(self, name, step)

    def getMetaDataNames(self):
        """Return all applicable meta data names."""
        names = []
        for dataset in self.datasets:
            # build up the name list
            if not names:
                names = list(dataset.metadata.keys())
            else:
                for name in names[:]:
                    if name not in dataset.metadata:
                        names.remove(name)
        return names

    def getMetaData(self, name):
        """Get meta data value.

        name -- meta data name
        returns meta data value
        """
        try:
            return self.datasets[0].metadata[name]
        except (KeyError, IndexError):
            return None

    def _getData(self, id, name, step=-1):
        """Get any data member from snapshots.

        id   -- reference to a Fitting/Calculation/Phase/DataSet object
        name -- data item name
        step -- step info, it can be:
                (1) a number ( -1 means latest step ): for single step
                (2) a list of numbers: for multiple steps
                (3) None: for all steps

        returns data object, be it a single number, a list, or a list of list
        """
        # find the unique index
        if len(self.snapshots) == 0:
            return None
        try:
            # if it is a 'int', it must be parameter. So only fitting has its value.
            if isinstance(name, int):
                id = self
            nameDict = self.dataNameDict[id._getStrId()]
            index = nameDict[name]
        except KeyError:
            return None  # data is not ready

        if step is None:
            return [snapshot[index] for snapshot in self.snapshots]
        elif isinstance(step, list):
            return [self.snapshots[i][index] for i in step]
        else:
            return self.snapshots[step][index]

    # Long new helper function
    def cmiConstrain(self, key, var, struc=None, dataset=None):
        """Constrain structure parameters into cmi receipe.
        key -- names of parameters, like pscale, lat(n).
        var -- var.formula represents names of constrains, like @1, @2 + 1.
        """
        key_ref, key_arg = self.__getRef(key)
        var_name = self.transVar(var.formula)

        if struc is not None:
            targets = self._structureCMITargets(struc)
            self._constrainCMIStructureTargets(key, key_ref, key_arg, var_name, targets)
        elif dataset is not None:
            targets = self._datasetCMITargets(dataset)
            self._constrainCMIDataSetTargets(key, key_ref, var_name, targets)
        else:
            if key_ref in ("qdamp", "qbroad", "dscale"):
                self._constrainCMIDataSetTargets(key, key_ref, var_name, self._datasetCMITargets(None))
            else:
                self._constrainCMIStructureTargets(key, key_ref, key_arg, var_name, self._structureCMITargets(None))

        return

    def _structureCMITargets(self, struc):
        """Return all CMI generator contexts for one structure."""
        targets = []
        for context in self._cmicontexts:
            for generator_context in context["generators"]:
                if struc is None or generator_context["structure"] is struc:
                    targets.append(generator_context)
        return targets

    def _datasetCMITargets(self, dataset):
        """Return all CMI contexts for one dataset."""
        return [context for context in self._cmicontexts if dataset is None or context["dataset"] is dataset]

    def _constrainCMIStructureTargets(self, key, key_ref, key_arg, var_name, targets):
        """Apply a structure-level constraint to srfit generator targets."""
        handled = True
        constrained_phase_scales = set()
        molecular_u_applied = False
        for target in targets:
            generator = target["generator"]
            if key_ref == 'pscale':
                scale_id = id(target["phase_scale"])
                if scale_id not in constrained_phase_scales:
                    self.cmirecipe.constrain(target["phase_scale"], var_name)
                    constrained_phase_scales.add(scale_id)
                continue
            if key_ref in MAGNETIC_FIT_PARAMETERS:
                if key_ref == "parascale" and target.get("magnetic_pdf_normalized"):
                    continue
                magnetic_pdf_parameters = target.get("magnetic_pdf_parameters")
                if magnetic_pdf_parameters is None or key_ref not in magnetic_pdf_parameters:
                    raise ControlValueError(
                        "Magnetic parameter %r is only available in a Magnetic Fit" % key_ref
                    )
                self.cmirecipe.constrain(magnetic_pdf_parameters[key_ref], var_name)
                continue
            if generator is None and key_ref == "lat" and key_arg in range(1, 7):
                lattice_parameter = target["magnetic_pdf_parameters"][f"lat({key_arg})"]
                self.cmirecipe.constrain(lattice_parameter, var_name)
                continue
            if generator is None and magnetic_moment_variable(key) is not None:
                self.cmirecipe.constrain(target["magnetic_pdf_parameters"][key], var_name)
                continue
            if generator is None:
                raise ControlValueError(
                    "Magnetic fits currently support phase scale refinement; "
                    "structure and peak-width constraints require an mPDF model parameter"
                )
            lat = generator.phase.getLattice()
            atoms = generator.phase.getScatterers()
            if key_ref == 'lat':
                if key_arg == 1:
                    self.cmirecipe.constrain(lat.a, var_name)
                elif key_arg == 2:
                    self.cmirecipe.constrain(lat.b, var_name)
                elif key_arg == 3:
                    self.cmirecipe.constrain(lat.c, var_name)
                elif key_arg == 4:
                    self.cmirecipe.constrain(lat.alpha, var_name)
                elif key_arg == 5:
                    self.cmirecipe.constrain(lat.beta, var_name)
                elif key_arg == 6:
                    self.cmirecipe.constrain(lat.gamma, var_name)
                else:
                    handled = False
            elif key_ref == 'delta1':
                self.cmirecipe.constrain(generator.delta1, var_name)
            elif key_ref == 'delta2':
                self.cmirecipe.constrain(generator.delta2, var_name)
            elif key_ref == 'sratio':
                if hasattr(generator, "sratio"):
                    self.cmirecipe.constrain(generator.sratio, var_name)
                else:
                    handled = False
            elif key_ref == 'uintra':
                molecular_u_applied = self._constrainCMIMolecularPDFU(
                    target, var_name, roles=("gm",), original_index=_oneBasedToZeroBased(key_arg)
                ) or molecular_u_applied
            elif key_ref == 'uinter':
                molecular_u_applied = self._constrainCMIMolecularPDFU(
                    target, var_name, roles=("gc", "gmp"), original_index=_oneBasedToZeroBased(key_arg)
                ) or molecular_u_applied
            elif key_ref == 'u11':
                if self._isMolecularPDFAtomADPConstraint(target, key_ref, key_arg):
                    continue
                atom = self._targetCMIAtom(target, atoms, key_arg)
                if atom is not None:
                    self.cmirecipe.constrain(atom.U11, var_name)
            elif key_ref == 'u22':
                if self._isMolecularPDFAtomADPConstraint(target, key_ref, key_arg):
                    continue
                atom = self._targetCMIAtom(target, atoms, key_arg)
                if atom is not None:
                    self.cmirecipe.constrain(atom.U22, var_name)
            elif key_ref == 'u33':
                if self._isMolecularPDFAtomADPConstraint(target, key_ref, key_arg):
                    continue
                atom = self._targetCMIAtom(target, atoms, key_arg)
                if atom is not None:
                    self.cmirecipe.constrain(atom.U33, var_name)
            elif key_ref == 'u12':
                if self._isMolecularPDFAtomADPConstraint(target, key_ref, key_arg):
                    continue
                atom = self._targetCMIAtom(target, atoms, key_arg)
                if atom is not None:
                    self.cmirecipe.constrain(atom.U12, var_name)
            elif key_ref == 'u13':
                if self._isMolecularPDFAtomADPConstraint(target, key_ref, key_arg):
                    continue
                atom = self._targetCMIAtom(target, atoms, key_arg)
                if atom is not None:
                    self.cmirecipe.constrain(atom.U13, var_name)
            elif key_ref == 'u23':
                if self._isMolecularPDFAtomADPConstraint(target, key_ref, key_arg):
                    continue
                atom = self._targetCMIAtom(target, atoms, key_arg)
                if atom is not None:
                    self.cmirecipe.constrain(atom.U23, var_name)
            elif key_ref == 'x':
                atom = self._targetCMIAtom(target, atoms, key_arg)
                if atom is not None:
                    self.cmirecipe.constrain(atom.x, var_name)
            elif key_ref == 'y':
                atom = self._targetCMIAtom(target, atoms, key_arg)
                if atom is not None:
                    self.cmirecipe.constrain(atom.y, var_name)
            elif key_ref == 'z':
                atom = self._targetCMIAtom(target, atoms, key_arg)
                if atom is not None:
                    self.cmirecipe.constrain(atom.z, var_name)
            elif key_ref == 'occ':
                atom = self._targetCMIAtom(target, atoms, key_arg)
                if atom is not None:
                    self.cmirecipe.constrain(atom.occupancy, var_name)
            else:
                handled = False
        if key_ref in ("uintra", "uinter") and not molecular_u_applied:
            handled = False
        if not handled:
            raise ControlValueError("Unsupported CMI constraint variable %r" % key)
        return

    def _isMolecularPDFAtomADPConstraint(self, target, key_ref, key_arg):
        """Return True when molecular Uintra/Uinter owns this atom ADP."""
        if key_ref not in ("u11", "u22", "u33", "u12", "u13", "u23"):
            return False
        struc = target["structure"]
        if not struc.hasMolecularMode() or key_arg is None:
            return False
        return key_arg - 1 in set(struc.getMoleculeAtomIndices())

    def _targetCMIAtom(self, target, atoms, key_arg):
        """Return generator atom matching a one-based original atom index."""
        atom_map = target.get("atom_map")
        original_index = key_arg - 1
        if atom_map is None:
            return atoms[original_index]
        if original_index not in atom_map:
            return None
        return atoms[atom_map.index(original_index)]

    def _constrainCMIMolecularPDFU(self, target, var_name, roles, original_index=None):
        """Constrain molecular mode isotropic ADP parameters on one target."""
        if target.get("molecular_role") not in roles:
            return False
        atoms = target["generator"].phase.getScatterers()
        atom_map = target.get("atom_map") or list(range(len(atoms)))
        selected = set(target["structure"].getMoleculeAtomIndices())
        if original_index is not None:
            if original_index not in selected or original_index not in atom_map:
                return False
            atom_indices = [atom_map.index(original_index)]
        elif target.get("molecular_role") == "gc":
            atom_indices = [idx for idx, original_idx in enumerate(atom_map) if original_idx in selected]
        else:
            atom_indices = range(len(atoms))
        for idx in atom_indices:
            atom = atoms[idx]
            self.cmirecipe.constrain(atom.U11, var_name)
            self.cmirecipe.constrain(atom.U22, var_name)
            self.cmirecipe.constrain(atom.U33, var_name)
        return True

    def _constrainCMIDataSetTargets(self, key, key_ref, var_name, targets):
        """Apply a dataset-level constraint to srfit contribution targets."""
        handled = True
        for target in targets:
            if key_ref == 'qdamp':
                for generator_context in target["generators"]:
                    generator = generator_context["generator"]
                    if generator is None:
                        raise ControlValueError("Magnetic mPDF peak width cannot be refined in this fit model")
                    self.cmirecipe.constrain(generator.qdamp, var_name)
            elif key_ref == 'qbroad':
                for generator_context in target["generators"]:
                    generator = generator_context["generator"]
                    if generator is None:
                        raise ControlValueError("Magnetic mPDF peak broadening cannot be refined in this fit model")
                    self.cmirecipe.constrain(generator.qbroad, var_name)
            elif key_ref == 'dscale':
                self.cmirecipe.constrain(target["contribution"].scale, var_name)
            else:
                handled = False
        if not handled:
            raise ControlValueError("Unsupported CMI constraint variable %r" % key)
        return

    def transVar(self, str):
        # input "@11"
        # output "var11"
        return str.replace("@", "var")

    def __getRef(self, var_string):
        # input pscale, output method_string = "pscale", arg_int = None
        # input lat(1), output method_string = "lat", arg_int = 1
        # input u11(2), output method_string = "u11", arg_int = 2
        """Return the actual reference to the variable in the var_string.

        This function must be called before trying to actually reference an
        internal variable. See the constrain method for an example.

        Raises:
            ControlValueError for unsupported CMI constraint variables
            ValueError if variable index does not exist (e.g. lat(7))
        """
        var_string = _convertCallable(var_string)
        arg_int = None
        try:
            method_string, arg_string = var_string.split("(")
            method_string = method_string.strip()
            arg_int = int(arg_string.strip(")").strip())
        except ValueError: #There is no arg_string
            method_string = var_string.strip()
        return method_string, arg_int


# Long helper routines
def _convertCallable(var):
    """Convert an object to the result of its call when callable.

    var -- string or callable object that returns string

    Return var or var().
    """
    if callable(var):
        rv = var()
    else:
        rv = var
    return rv


def _oneBasedToZeroBased(index):
    """Convert optional one-based atom index to zero-based index."""
    return None if index is None else index - 1

# End of file
