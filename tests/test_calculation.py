#!/usr/bin/env python
##############################################################################
#
# PDFgui            by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2008 trustees of the Michigan State University.
#                   All rights reserved.
#
# File coded by:    Pavol Juhas
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE.txt for license information.
#
##############################################################################
"""Unit tests for calculation.py."""


import unittest

from diffpy.pdfgui.control.calculation import Calculation
from diffpy.pdfgui.control.controlerrors import ControlValueError
from diffpy.pdfgui.control.pdfguicontrol import PDFGuiControl


##############################################################################
class TestCalculation(unittest.TestCase):
    def setUp(self):
        self.calc = Calculation("calc")
        return

    def tearDown(self):
        return

    #   def test___init__(self):
    #       """check Calculation.__init__()
    #       """
    #       return
    #
    #   def test__getStrId(self):
    #       """check Calculation._getStrId()
    #       """
    #       return

    def test_setRGrid(self):
        """Check Calculation.setRGrid()"""

        # helper function
        def rgriddata(calc):
            rv = (calc.rmin, calc.rstep, calc.rmax, calc.rlen)
            return rv

        # original data:
        rgd0 = rgriddata(self.calc)
        # test input argument checks
        self.assertRaises(ControlValueError, self.calc.setRGrid, rmin=-1)
        self.assertRaises(ControlValueError, self.calc.setRGrid, rmin=0)
        self.assertRaises(ControlValueError, self.calc.setRGrid, rmin=500)
        self.assertRaises(ControlValueError, self.calc.setRGrid, rstep=0)
        self.assertRaises(ControlValueError, self.calc.setRGrid, rmax=1e-10)
        # data should be the same
        self.assertEqual(rgd0, rgriddata(self.calc))
        # check round-offs for very close values
        self.calc.setRGrid(1, 0.2, 10.0 - 1e-14)
        self.assertEqual(1, self.calc.rmin)
        self.assertEqual(10, self.calc.rmax)
        self.assertEqual(0.2, self.calc.rstep)
        self.assertEqual(46, self.calc.rlen)
        # range should cover the argument range.
        self.calc.setRGrid(1, 0.7, 10)
        self.assertEqual(1, self.calc.rmin)
        self.assertTrue(10 < self.calc.rmax)
        self.assertEqual(0.7, self.calc.rstep)
        return

    def test_calculate_with_srreal_calculators(self):
        """Check Calculation.calculate() uses srreal PC and DPC engines."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        control.loadStructure(fit, "tests/testdata/Ni.stru")
        for pctype in ("PC", "DPC"):
            calc = control.newCalculation(fit, "calc_" + pctype)
            calc.pctype = pctype
            calc.qmax = 20.0
            calc.setRGrid(1.0, 0.1, 5.0)
            calc.calculate()
            self.assertEqual(40, len(calc.rcalc))
            self.assertEqual(40, len(calc.Gcalc))
            self.assertNotEqual(0.0, calc.Gcalc[0])
        return

    def test_calculate_populates_cmi_output(self):
        """Check Calculation.calculate() records CMI output text."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        control.loadStructure(fit, "tests/testdata/Ni.stru")
        calc = control.newCalculation(fit, "calc_output")
        calc.qmax = 20.0
        calc.setRGrid(1.0, 0.1, 5.0)
        calc.calculate()

        self.assertIn("CMI RESULTS", calc.cmiresults)
        self.assertIn("Allocated PDF data set 1  (r = 1 to 5 A, 40 points) ...", calc.cmiresults)
        self.assertIn("Calculating PDF ...", calc.cmiresults)
        self.assertIn("END OF CMI RESULTS", calc.cmiresults)
        return

    def test_start_exposes_calculation_cmi_output(self):
        """Check PDFGuiControl.start() exposes calculation output."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        control.loadStructure(fit, "tests/testdata/Ni.stru")
        calc = control.newCalculation(fit, "calc_output")
        calc.qmax = 20.0
        calc.setRGrid(1.0, 0.1, 5.0)

        control.start([calc])

        self.assertIn("CMI RESULTS", control.getCMIOutput())
        control.resetCMIOutput()
        self.assertIsNone(calc.cmiresults)
        return

    def test_xyz_structure_defaults_to_debye_calculation(self):
        """Check xyz structures default new calculations to DebyePDF."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        struc = control.loadStructure(fit, "tests/testdata/CdSe.xyz")
        self.assertTrue(struc.hasCartesianCoordinates())
        calc = control.newCalculation(fit, "calc_xyz")
        self.assertEqual("DPC", calc.pctype)
        calc.setRGrid(1.0, 0.1, 5.0)
        calc.calculate()
        self.assertEqual(40, len(calc.rcalc))
        self.assertEqual(40, len(calc.Gcalc))
        return

    def test_calculate_rejects_unknown_engine_options(self):
        """Check Calculation.calculate() rejects unsupported CMI options."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        control.loadStructure(fit, "tests/testdata/Ni.stru")
        calc = control.newCalculation(fit, "calc_bad")
        calc.pctype = "bad"
        self.assertRaises(ControlValueError, calc.calculate)
        calc.pctype = "PC"
        calc.stype = "bad"
        self.assertRaises(ControlValueError, calc.calculate)
        return

    def test_calculate_with_neutron_scattering(self):
        """Check Calculation.calculate() supports neutron scattering."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        control.loadStructure(fit, "tests/testdata/Ni.stru")
        calc = control.newCalculation(fit, "calc_n")
        calc.stype = "N"
        calc.qmax = 20.0
        calc.setRGrid(1.0, 0.1, 5.0)
        calc.calculate()
        self.assertEqual(40, len(calc.Gcalc))
        return

    def test_stepcut_hard_cuts_calculated_pdf(self):
        """Check stepcut envelope truncates phase PDF above cutoff."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        struc = control.loadStructure(fit, "tests/testdata/Ni.stru")
        struc.setvar("stepcut", 3.0)
        calc = control.newCalculation(fit, "calc_stepcut")
        calc.qmax = 20.0
        calc.setRGrid(1.0, 0.1, 5.0)
        calc.calculate()
        for r, g in zip(calc.rcalc, calc.Gcalc):
            if r > 3.0:
                self.assertEqual(0.0, g)
        return

    def test_sratio_rcut_changes_short_range_peak_widths(self):
        """Check PDFfit sratio/rcut broadening affects calculated PDF."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        struc = control.loadStructure(fit, "tests/testdata/Ni.stru")
        calc = control.newCalculation(fit, "calc_sratio")
        calc.qmax = 20.0
        calc.setRGrid(1.0, 0.02, 5.0)
        calc.calculate()
        baseline = list(calc.Gcalc)

        struc.setvar("rcut", 4.0)
        struc.setvar("sratio", 2.0)
        calc.calculate()
        broadened = list(calc.Gcalc)

        self.assertEqual(len(baseline), len(broadened))
        self.assertTrue(any(abs(a - b) > 1e-8 for a, b in zip(baseline, broadened)))
        return

    def test_sratio_without_rcut_keeps_default_pdf(self):
        """Check sratio has no PDFfit effect when rcut is not set."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        struc = control.loadStructure(fit, "tests/testdata/Ni.stru")
        calc = control.newCalculation(fit, "calc_sratio_no_rcut")
        calc.qmax = 20.0
        calc.setRGrid(1.0, 0.1, 5.0)
        calc.calculate()
        baseline = list(calc.Gcalc)

        struc.setvar("sratio", 2.0)
        calc.calculate()
        self.assertEqual(baseline, calc.Gcalc)
        return

    def test_calculate_with_zero_qmax_uses_untruncated_limit(self):
        """Check qmax=0 uses an internal untruncated limit for PC and DPC."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        control.loadStructure(fit, "tests/testdata/Ni.stru")
        for pctype in ("PC", "DPC"):
            calc = control.newCalculation(fit, "calc_%s_zero_qmax" % pctype)
            calc.pctype = pctype
            calc.qmax = 0.0
            calc.setRGrid(1.0, 0.1, 5.0)
            calc.calculate()
            self.assertEqual(0.0, calc.qmax)
            self.assertEqual(40, len(calc.Gcalc))
        return

    def test_calculate_honors_zero_phase_scale(self):
        """Check Calculation.calculate() applies phase scale exactly."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        struc = control.loadStructure(fit, "tests/testdata/Ni.stru")
        struc.setvar("pscale", 0.0)
        calc = control.newCalculation(fit, "calc_zero_phase")
        calc.qmax = 20.0
        calc.setRGrid(1.0, 0.1, 5.0)
        calc.calculate()
        self.assertEqual(40, len(calc.Gcalc))
        self.assertEqual([0.0] * 40, calc.Gcalc)
        return

    def test_calculate_supports_index_pair_selection(self):
        """Check Calculation.calculate() supports CMI atom index masks."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        struc = control.loadStructure(fit, "tests/testdata/Ni.stru")
        calc = control.newCalculation(fit, "calc_index_pair")
        calc.qmax = 20.0
        calc.setRGrid(1.0, 0.1, 5.0)
        struc.setSelectedPairs("1-1")
        calc.calculate()
        self.assertEqual(40, len(calc.Gcalc))
        self.assertNotEqual([0.0] * 40, calc.Gcalc)
        return

    def test_molecular_mode_calculates_component_formula(self):
        """Check molecular PDF calculation uses Gm + Gc - Gmprime."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        struc = control.loadStructure(fit, "tests/testdata/Ni.stru")
        struc.setMolecularMode(True)
        struc.setMoleculeAtoms("1:2")
        struc.setvar("uintra", 0.002)
        struc.setvar("uinter", 0.02)
        calc = control.newCalculation(fit, "calc_molecular")
        calc.qmax = 20.0
        calc.setRGrid(1.0, 0.1, 5.0)

        calc.calculate()

        components = calc.molecular_components[struc.name]
        expected = [
            gm + gc - gmp
            for gm, gc, gmp in zip(components["Gm"], components["Gc"], components["Gmprime"])
        ]
        self.assertEqual(40, len(calc.Gcalc))
        self.assertEqual(40, len(components["Ginter"]))
        for observed, value in zip(calc.Gcalc, expected):
            self.assertAlmostEqual(observed, value, places=10)
        return

    def test_molecular_calculation_qmax_zero_uses_untruncated_internal_qmax(self):
        """Check qmax=0 works for molecular PDF calculations."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        struc = control.loadStructure(fit, "tests/testdata/Ni.stru")
        struc.setMolecularMode(True)
        struc.setMoleculeAtoms("1:2")
        calc = control.newCalculation(fit, "calc_molecular_qmax_zero")
        calc.qmax = 0.0
        calc.setRGrid(1.0, 0.1, 5.0)

        calc.calculate()

        self.assertEqual(40, len(calc.Gcalc))
        self.assertNotEqual([0.0] * 40, calc.Gcalc)
        self.assertEqual(0.0, calc.qmax)
        return

    def test_molecular_calculation_uses_periodic_crystal_component(self):
        """Check Gm/Gmprime use DebyePDF and Gc uses periodic PDF."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        struc = control.loadStructure(fit, "tests/testdata/Ni.stru")
        struc.setMolecularMode(True)
        struc.setMoleculeAtoms("1:2")
        calc = control.newCalculation(fit, "calc_molecular_pc_types")
        calc.pctype = "DPC"
        calc.qmax = 20.0
        calc.setRGrid(1.0, 0.1, 5.0)
        created = []
        new_generator = calc._newMolecularCMIPDFGenerator

        def record_generator(name, pctype):
            created.append((name, pctype))
            return new_generator(name, pctype)

        calc._newMolecularCMIPDFGenerator = record_generator

        calc.calculate()

        self.assertEqual([("gm", "DPC"), ("gc", "PC"), ("gmp", "DPC")], created)
        return

    def test_molecular_mode_does_not_mutate_structure_adps(self):
        """Check molecular ADPs are applied on temporary structure copies."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        struc = control.loadStructure(fit, "tests/testdata/Ni.stru")
        original_u11 = [atom.U[0, 0] for atom in struc]
        struc.setMolecularMode(True)
        struc.setMoleculeAtoms("1:2")
        struc.setvar("uintra", 0.002)
        struc.setvar("uinter", 0.02)
        calc = control.newCalculation(fit, "calc_molecular_adps")
        calc.qmax = 20.0
        calc.setRGrid(1.0, 0.1, 5.0)

        calc.calculate()

        self.assertEqual(original_u11, [atom.U[0, 0] for atom in struc])
        return

    def test_molecular_crystal_component_only_changes_selected_atom_adps(self):
        """Check Uinter applies only to molecule atoms in the crystal term."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        struc = control.loadStructure(fit, "tests/testdata/Ni.stru")
        struc.setMolecularMode(True)
        struc.setMoleculeAtoms("1:2")
        calc = control.newCalculation(fit, "calc_molecular_selected_adps")

        crystal = calc._structureWithSelectedIsotropicU(struc, 0.02, struc.getMoleculeAtomIndices())

        self.assertEqual(0.02, crystal[0].U[0, 0])
        self.assertEqual(0.02, crystal[1].U[1, 1])
        self.assertEqual(struc[2].U[0, 0], crystal[2].U[0, 0])
        self.assertEqual(struc[3].U[1, 1], crystal[3].U[1, 1])
        return

    def test_sratio_rcut_supports_type_pair_selection(self):
        """Check PDFfit sharpness works with type partial PDFs."""
        control = PDFGuiControl()
        fit = control.newFitting("fit")
        struc = control.loadStructure(fit, "tests/testdata/CdSe_bulk_wur.stru")
        struc.setvar("rcut", 4.0)
        struc.setvar("sratio", 2.0)
        totals = {}
        for pair in ("Cd-Cd", "Se-Se", "Cd-Se"):
            struc.setSelectedPairs(pair)
            calc = control.newCalculation(fit, "calc_" + pair)
            calc.qmax = 20.0
            calc.setRGrid(1.0, 0.1, 6.0)
            calc.calculate()
            self.assertEqual(50, len(calc.Gcalc))
            totals[pair] = sum(abs(g) for g in calc.Gcalc)
        self.assertEqual(3, len(set(totals.values())))
        return


#   def test_start(self):
#       """check Calculation.start()
#       """
#       return
#
#   def test_calculate(self):
#       """check Calculation.calculate()
#       """
#       return
#
#   def test_write(self):
#       """check Calculation.write()
#       """
#       return
#
#   def test_writeStr(self):
#       """check Calculation.writeStr()
#       """
#       return
#
#   def test_load(self):
#       """check Calculation.load()
#       """
#       return
#
#   def test_save(self):
#       """check Calculation.save()
#       """
#       return
#
#   def test_copy(self):
#       """check Calculation.copy()
#       """
#       return
#
#   def test_getYNames(self):
#       """check Calculation.getYNames()
#       """
#       return
#
#   def test_getXNames(self):
#       """check Calculation.getXNames()
#       """
#       return
#
#   def test_getData(self):
#       """check Calculation.getData()
#       """
#       return
#
#   def test_getMetaDataNames(self):
#       """check Calculation.getMetaDataNames()
#       """
#       return
#
#   def test_getMetaData(self):
#       """check Calculation.getMetaData()
#       """
#       return
#
#   def test_close(self):
#       """check Calculation.close()
#       """
#       return

# End of class TestCalculation


if __name__ == "__main__":
    unittest.main()

# End of file
