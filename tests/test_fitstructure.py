#!/usr/bin/env python

"""Unit tests for class FitStructure."""


import unittest

import pytest
from testutils import datafile

from diffpy.pdfgui.control.constraint import Constraint
from diffpy.pdfgui.control.controlerrors import ControlStatusError, ControlTypeError, ControlValueError
from diffpy.pdfgui.control.fitstructure import FitStructure
from diffpy.pdfgui.control.pdfstructure import PDFStructure
from diffpy.structure import Structure

# ----------------------------------------------------------------------------


class RecordingCalculator:
    def __init__(self):
        self.type_masks = []
        self.pair_masks = []

    def setTypeMask(self, first, second, enabled):
        self.type_masks.append((first, second, enabled))

    def setPairMask(self, first, second, enabled):
        self.pair_masks.append((first, second, enabled))


# ----------------------------------------------------------------------------


class TestFitStructure(unittest.TestCase):
    def setUp(self):
        self.stru = FitStructure("noname")
        return

    def tearDown(self):
        return

    def test___init__(self):
        """Check FitStructure.__init__()"""
        stru = self.stru
        self.assertEqual("noname", stru.name)
        self.assertEqual("all-all", stru.selected_pairs)
        self.assertFalse(stru.hasCartesianCoordinates())
        self.assertFalse(stru.hasMolecularMode())
        self.assertEqual("all", stru.getMoleculeAtoms())
        self.assertEqual(0.001, stru.getvar("uintra"))
        self.assertEqual(0.01, stru.getvar("uinter"))
        return

    def test_read_xyz_uses_cartesian_coordinates(self):
        """Check xyz files are marked as Cartesian-only structures."""
        stru = self.stru
        stru.read(datafile("CdSe.xyz"))
        self.assertTrue(stru.hasCartesianCoordinates())
        self.assertEqual((1.0, 1.0, 1.0, 90.0, 90.0, 90.0), stru.lattice.abcABG())
        self.assertEqual("Cd", stru[0].element)
        self.assertEqual([0.0, 3.0385, 3.0385], list(stru[0].xyz))
        self.assertEqual("Se", stru[1].element)
        self.assertEqual([1.51925, 4.55775, 4.55775], list(stru[1].xyz))
        return

    def test_copy_preserves_xyz_cartesian_marker(self):
        """Check FitStructure.copy keeps xyz coordinate semantics."""
        stru = self.stru
        stru.read(datafile("CdSe.xyz"))
        stru.setMolecularMode(True)
        stru.setMoleculeAtoms("1:2")
        stru.setvar("uintra", 0.002)
        stru.setvar("uinter", 0.02)
        copystru = stru.copy()
        self.assertTrue(copystru.hasCartesianCoordinates())
        self.assertTrue(copystru.hasMolecularMode())
        self.assertEqual("1:2", copystru.getMoleculeAtoms())
        self.assertEqual(0.002, copystru.getvar("uintra"))
        self.assertEqual(0.02, copystru.getvar("uinter"))
        self.assertEqual((1.0, 1.0, 1.0, 90.0, 90.0, 90.0), copystru.lattice.abcABG())
        self.assertEqual([0.0, 3.0385, 3.0385], list(copystru[0].xyz))
        return

    def test_molecule_atom_selection_uses_atom_selection_syntax(self):
        """Check molecule atom selections are validated and normalized."""
        stru = self.stru
        stru.read(datafile("Ni.stru"), format="pdffit")

        stru.setMoleculeAtoms("1:2, Ni")

        self.assertEqual("1:2, Ni", stru.getMoleculeAtoms())
        self.assertEqual([0, 1, 2, 3], stru.getMoleculeAtomIndices())
        with pytest.raises(ControlValueError, match="Molecule atom selection"):
            stru.setMoleculeAtoms("Cl")
        return

    #   def test__update_custom_spacegroup(self):
    #       """check FitStructure._update_custom_spacegroup()
    #       """
    #       return

    #   def test_read(self):
    #       """check FitStructure.read()
    #       """
    #       return

    #   def test_readStr(self):
    #       """check FitStructure.readStr()
    #       """
    #       return

    def test___getattr__(self):
        """Check FitStructure.__getattr__()"""
        stru = self.stru
        self.assertTrue(stru is stru.initial)
        self.assertRaises(AttributeError, eval, "stru.notdefined", locals())
        return

    def test__getStrId(self):
        """Check FitStructure._getStrId()"""
        stru = self.stru
        self.assertEqual("p_noname", stru._getStrId())
        return

    #   def test_clearRefined(self):
    #       """check FitStructure.clearRefined()
    #       """
    #       return

    #   def test_obtainRefined(self):
    #       """check FitStructure.obtainRefined()
    #       """
    #       return

    def test_findParameters(self):
        """Check FitStructure.findParameters()"""
        stru = self.stru
        stru.read(datafile("Ni.stru"), format="pdffit")
        for a in stru.initial:
            a.Uiso = 0.00126651
        stru.constraints["lat(4)"] = Constraint("@1")
        stru.constraints["y(2)"] = Constraint("@3 + 0.4")
        stru.constraints["u11(3)"] = Constraint("@7 * 3.0")
        pd = stru.findParameters()
        self.assertEqual([1, 3, 7], sorted(pd.keys()))
        self.assertEqual(90, pd[1].initialValue())
        self.assertEqual(0.5 - 0.4, pd[3].initialValue())
        self.assertEqual(0.00126651 / 3.0, pd[7].initialValue())
        return

    def test_applyParameters(self):
        """Check FitStructure.applyParameters()"""
        stru = self.stru
        stru.read(datafile("Ni.stru"), format="pdffit")
        for a in stru.initial:
            a.Uiso = 0.00126651
        stru.constraints["lat(4)"] = Constraint("@1")
        stru.constraints["u11(3)"] = Constraint("@7 * 3.0")
        pd = stru.findParameters()
        # adjust Parameter instances in pd
        pd[1].setInitial(99)
        pd[7].setInitial(0.5)
        stru.applyParameters(pd)
        self.assertEqual(99, stru.lattice.alpha)
        self.assertEqual(1.5, stru[2].U11)
        # pd values can be floats
        pd[1] = 89
        stru.applyParameters(pd)
        self.assertEqual(89, stru.lattice.alpha)
        return

    def test_changeParameterIndex(self):
        """Check FitStructure.changeParameterIndex()"""
        stru = self.stru
        stru.constraints["pscale"] = Constraint("@7+3")
        stru.changeParameterIndex(7, 13)
        self.assertEqual("@13+3", stru.constraints["pscale"].formula)
        stru.changeParameterIndex(2, 19)
        self.assertEqual("@13+3", stru.constraints["pscale"].formula)
        return

    def test_obtainRefined_rejects_legacy_server_api(self):
        """Check FitStructure.obtainRefined() is no longer server-backed."""
        with pytest.raises(ControlStatusError, match="Fitting.refine_step"):
            self.stru.obtainRefined()
        return

    def test_applyPairSelection_rejects_legacy_server_api(self):
        """Check FitStructure.applyPairSelection() requires CMI calculators."""
        with pytest.raises(ControlStatusError, match="applyCMIPairSelection"):
            self.stru.applyPairSelection()
        return

    def test_applyCMIPairSelection_handles_pair_selection_flags(self):
        """Check FitStructure.applyCMIPairSelection() handles pair lists."""
        stru = self.stru
        stru.read(datafile("Ni.stru"), format="pdffit")
        stru.selected_pairs = "1:2-3:4"
        pc = RecordingCalculator()
        stru.applyCMIPairSelection(pc)
        self.assertEqual(
            [
                ("all", "all", False),
            ],
            pc.type_masks,
        )
        self.assertEqual(
            [
                (0, 2, True),
                (0, 3, True),
                (1, 2, True),
                (1, 3, True),
            ],
            pc.pair_masks,
        )
        return

    # tested in insertAtoms and deleteAtoms
    #   def test__popAtomConstraints(self):
    #       """check FitStructure._popAtomConstraints()
    #       """
    #       return

    #   def test__restoreAtomConstraints(self):
    #       """check FitStructure._restoreAtomConstraints()
    #       """
    #       return

    def test_insertAtoms(self):
        """Check FitStructure.insertAtoms()"""
        from diffpy.structure import Atom

        stru = self.stru
        stru.read(datafile("Ni.stru"), format="pdffit")
        cns = Constraint("@1")
        stru.constraints["x(2)"] = cns
        stru.insertAtoms(0, [Atom("Na", (0, 0, 0))])
        self.assertEqual(5, len(stru))
        self.assertEqual(1, len(stru.constraints))
        self.assertTrue(cns is stru.constraints["x(3)"])
        stru.insertAtoms(5, [Atom("Cl", (0, 0, 0))])
        self.assertTrue(["x(3)"] == list(stru.constraints.keys()))
        return

    def test_deleteAtoms(self):
        """Check FitStructure.deleteAtoms()"""
        stru = self.stru
        stru.read(datafile("Ni.stru"), format="pdffit")
        cns = Constraint("@1")
        stru.constraints["x(2)"] = cns
        stru.deleteAtoms([3])
        self.assertEqual(["x(2)"], list(stru.constraints.keys()))
        self.assertTrue(cns is next(iter(stru.constraints.values())))
        stru.deleteAtoms([0])
        self.assertEqual(["x(1)"], list(stru.constraints.keys()))
        self.assertTrue(cns is next(iter(stru.constraints.values())))
        stru.deleteAtoms([0])
        self.assertEqual({}, stru.constraints)
        return

    #   def test_expandSuperCell(self):
    #       """check FitStructure.expandSuperCell()
    #       """
    #       return
    #
    #
    #   def test_isSpaceGroupPossible(self):
    #       """check FitStructure.isSpaceGroupPossible()
    #       """
    #       return
    #
    #
    #   def test_getSpaceGroupList(self):
    #       """check FitStructure.getSpaceGroupList()
    #       """
    #       return
    #
    #
    #   def test_getSpaceGroup(self):
    #       """check FitStructure.getSpaceGroup()
    #       """
    #       return
    #
    #
    #   def test_expandAsymmetricUnit(self):
    #       """check FitStructure.expandAsymmetricUnit()
    #       """
    #       return
    #
    #
    #   def test_applySymmetryConstraints(self):
    #       """check FitStructure.applySymmetryConstraints()
    #       """
    #       return
    #
    #
    #   def test_setSelectedPairs(self):
    #       """check FitStructure.setSelectedPairs()
    #       """
    #       return
    #
    #
    #   def test_getSelectedPairs(self):
    #       """check FitStructure.getSelectedPairs()
    #       """
    #       return

    def test_getPairSelectionFlags(self):
        """Check FitStructure.getPairSelectionFlags()"""
        cdse = self.stru
        cdse.read(datafile("CdSe_bulk_wur.stru"), format="pdffit")
        self.assertEqual("all-all", cdse.getSelectedPairs())
        psf = cdse.getPairSelectionFlags()
        self.assertEqual(4 * [True], psf["firstflags"])
        self.assertEqual(4 * [True], psf["secondflags"])
        psf = cdse.getPairSelectionFlags("Cd-Cd")
        self.assertEqual(2 * [True] + 2 * [False], psf["firstflags"])
        self.assertEqual(psf["firstflags"], psf["secondflags"])
        psf = cdse.getPairSelectionFlags("all-all, !Cd-")
        self.assertEqual(2 * [False] + 2 * [True], psf["firstflags"])
        self.assertEqual(4 * [True], psf["secondflags"])
        psf = cdse.getPairSelectionFlags("all-all, -!Cd")
        self.assertEqual(4 * [True], psf["firstflags"])
        self.assertEqual(2 * [False] + 2 * [True], psf["secondflags"])
        psf = cdse.getPairSelectionFlags("Cd-3:4")
        self.assertEqual(2 * [True] + 2 * [False], psf["firstflags"])
        self.assertEqual(2 * [False] + 2 * [True], psf["secondflags"])
        psf = cdse.getPairSelectionFlags("all-all, !Se-!Se")
        self.assertEqual(2 * [True] + 2 * [False], psf["firstflags"])
        self.assertEqual(2 * [True] + 2 * [False], psf["secondflags"])
        psf = cdse.getPairSelectionFlags("all-all, !Se-, -!Se")
        self.assertEqual(2 * [True] + 2 * [False], psf["firstflags"])
        self.assertEqual(2 * [True] + 2 * [False], psf["secondflags"])
        psf = cdse.getPairSelectionFlags("1-all")
        self.assertEqual([True] + 3 * [False], psf["firstflags"])
        self.assertEqual(4 * [True], psf["secondflags"])
        return

    #   def test_applyPairSelection(self):
    #       """check FitStructure.applyPairSelection()
    #       """
    #       return

    def test_copy(self):
        """Check FitStructure.copy()"""
        stru2 = self.stru.copy()
        self.assertEqual("noname", stru2.name)
        stru3 = Structure()
        self.assertRaises(ControlTypeError, stru2.copy, stru3)
        self.stru.refined = PDFStructure("refined-name")
        stru4 = self.stru.copy()
        self.assertIsNot(self.stru.refined, stru4.refined)
        self.assertEqual("refined-name", stru4.refined.name)
        return


#   def test_load(self):
#       """check FitStructure.load()
#       """
#       return
#
#
#   def test_save(self):
#       """check FitStructure.save()
#       """
#       return
#
#
#   def test_getYNames(self):
#       """check FitStructure.getYNames()
#       """
#       return
#
#
#   def test_getXNames(self):
#       """check FitStructure.getXNames()
#       """
#       return
#
#
#   def test_getData(self):
#       """check FitStructure.getData()
#       """
#       return


# End of class TestFitStructure

# ----------------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()

# End of file
