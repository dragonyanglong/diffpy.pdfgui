#!/usr/bin/env python
##############################################################################
#
# diffpy.pdfgui     Complex Modeling Initiative
#                   (c) 2019 Brookhaven Science Associates,
#                   Brookhaven National Laboratory.
#                   All rights reserved.
#
# File coded by:    Pavol Juhas
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE.txt for license information.
#
##############################################################################
"""Unit tests for PhaseConfigurePanel class."""

import unittest

import wx
from testutils import GUITestCase, clickcell, datafile, overrideclipboard, tooltiptext

from diffpy.pdfgui.gui.mainframe import MainFrame
from diffpy.pdfgui.gui.phaseconfigurepanel import PhaseConfigurePanel

# ----------------------------------------------------------------------------


class TestPhaseConfigurePanel(GUITestCase):
    @classmethod
    def setUpClass(cls):
        GUITestCase.setUpClass()
        GUITestCase.setCmdArgs([datafile("lcmo.ddp")])
        cls.app = wx.App()
        cls.frame = MainFrame(None, -1, "")
        tree = cls.frame.treeCtrlMain
        fits = tree.GetChildren(tree.root)
        phases = tree.GetPhases(fits[0])
        cls.original_phase = phases[0]
        cls.frame.makeTreeSelection(cls.original_phase)
        return

    @classmethod
    def tearDownClass(cls):
        cls.frame.Close()
        cls.app.Destroy()
        GUITestCase.tearDownClass()
        return

    def setUp(self):
        structure = self.frame.treeCtrlMain.GetControlData(self.original_phase)
        structure.setMolecularMode(False)
        self.frame.treeCtrlMain.UnselectAll()
        self.frame.makeTreeSelection(self.original_phase)
        self.panel = self.frame.rightPanel.notebook_phase.GetPage(0)
        assert isinstance(self.panel, PhaseConfigurePanel)
        return

    def test_restrictConstrainedParameters(self):
        "check restrictConstrainedParameters function"
        panel = self.panel
        grid = self.panel.gridAtoms
        self.assertTrue(panel.textCtrlScaleFactor.IsEditable())
        self.assertFalse(panel.textCtrlDelta1.IsEditable())
        self.assertTrue(grid.IsReadOnly(0, 1))
        self.assertFalse(grid.IsReadOnly(0, 3))
        self.assertEqual("@1", tooltiptext(panel.textCtrlA))
        return

    def test_phase_numeric_textctrl_widths(self):
        "check phase notebook numeric text boxes use uniform width"
        phasepanel = self.frame.rightPanel
        nb = phasepanel.notebook_phase

        panel = nb.GetPage(0)
        widths = {getattr(panel, name).GetMinSize().width for name in panel.lConstraintsMap}
        self.assertEqual({panel.NUMERIC_TEXTCTRL_SIZE[0]}, widths)

        panel = nb.GetPage(1)
        widths = {getattr(panel, name).GetMinSize().width for name in panel._numericTextCtrls}
        self.assertEqual({panel.NUMERIC_TEXTCTRL_SIZE[0]}, widths)

        panel = nb.GetPage(2)
        widths = {getattr(panel, name).GetMinSize().width for name in panel._numericTextCtrls}
        self.assertEqual({panel.NUMERIC_TEXTCTRL_SIZE[0]}, widths)
        return

    def test_xyz_phase_lattice_is_read_only(self):
        "check xyz phase lattice controls and Cartesian coordinates"
        tree = self.frame.treeCtrlMain
        fit = tree.AddFit("XYZ Fit")
        phase = tree.AddPhase(fit, "CdSe.xyz", filename=datafile("CdSe.xyz"))
        tree.UnselectAll()
        self.frame.makeTreeSelection(phase)
        panel = self.frame.rightPanel.notebook_phase.GetPage(0)

        self.assertTrue(panel.structure.hasCartesianCoordinates())
        self.assertEqual("1.0", panel.textCtrlA.GetValue())
        self.assertEqual("1.0", panel.textCtrlB.GetValue())
        self.assertEqual("1.0", panel.textCtrlC.GetValue())
        self.assertEqual("90.0", panel.textCtrlAlpha.GetValue())
        self.assertEqual("90.0", panel.textCtrlBeta.GetValue())
        self.assertEqual("90.0", panel.textCtrlGamma.GetValue())
        for textctrl in (
            panel.textCtrlA,
            panel.textCtrlB,
            panel.textCtrlC,
            panel.textCtrlAlpha,
            panel.textCtrlBeta,
            panel.textCtrlGamma,
        ):
            self.assertFalse(textctrl.IsEditable())
        self.assertEqual("0.0", panel.gridAtoms.GetCellValue(0, 1))
        self.assertEqual("3.0385", panel.gridAtoms.GetCellValue(0, 2))
        self.assertEqual("3.0385", panel.gridAtoms.GetCellValue(0, 3))
        return

    def test_regular_configure_hides_molecular_controls(self):
        "check regular phase configure keeps molecular controls hidden"
        panel = self.panel
        self.assertEqual("Phase Configuration", panel.labelPanelName.GetLabel())
        self.assertFalse(panel.labelMoleculeAtoms.IsShown())
        self.assertFalse(panel.textCtrlUintra.IsShown())
        return

    def test_regular_phase_uses_legacy_phase_tabs(self):
        "check ordinary phases keep the legacy three-tab layout"
        nb = self.frame.rightPanel.notebook_phase
        labels = [nb.GetPageText(i) for i in range(nb.GetPageCount())]
        self.assertEqual(["Configure", "Constraints", "Results"], labels)
        return

    def test_molecular_phase_uses_molecular_configure_tab(self):
        "check molecular phases expose MolecularConfigure as the first tab"
        tree = self.frame.treeCtrlMain
        fit = tree.AddFit("Molecular Tab Fit")
        phase = tree.AddPhase(fit, "Ni.stru", filename=datafile("Ni.stru"))
        structure = tree.GetControlData(phase)
        structure.setMolecularMode(True)
        structure.setMoleculeAtoms("all")
        tree.UnselectAll()
        self.frame.makeTreeSelection(phase)

        phasepanel = self.frame.rightPanel
        nb = phasepanel.notebook_phase
        labels = [nb.GetPageText(i) for i in range(nb.GetPageCount())]
        self.assertEqual(["MolecularConfigure", "Constraints", "Results"], labels)
        panel = nb.GetPage(0)
        self.assertEqual("Molecular Phase Configuration", panel.labelPanelName.GetLabel())
        self.assertTrue(panel.labelMoleculeAtoms.IsShown())
        return

    def test_molecular_mode_marks_selected_atom_adps_read_only(self):
        "check Configure atom ADPs owned by molecular mode are read-only"
        tree = self.frame.treeCtrlMain
        fit = tree.AddFit("Molecular ADP Fit")
        phase = tree.AddPhase(fit, "Ni.stru", filename=datafile("Ni.stru"))
        tree.UnselectAll()
        self.frame.makeTreeSelection(phase)
        panel = self.frame.rightPanel.notebook_phase.GetPage(0)
        panel.structure.setMolecularMode(True)
        panel.structure.setMoleculeAtoms("1:2")

        panel.refresh()

        self.assertTrue(panel.gridAtoms.IsReadOnly(0, 4))
        self.assertTrue(panel.gridAtoms.IsReadOnly(1, 9))
        self.assertFalse(panel.gridAtoms.IsReadOnly(2, 4))
        return

    def test_molecular_configure_updates_phase(self):
        "check molecular PDF controls on Configure update phase settings"
        panel = self.panel
        structure = panel.structure
        structure.setMolecularMode(True)
        panel.refresh()
        panel.textCtrlUintra.SetValue("0.002")
        panel._focusedText = "0.001"
        event = wx.FocusEvent(wx.EVT_KILL_FOCUS.typeId, panel.textCtrlUintra.GetId())
        event.SetEventObject(panel.textCtrlUintra)
        panel.onKillFocus(event)
        panel.textCtrlUinter.SetValue("0.02")
        panel._focusedText = "0.01"
        event = wx.FocusEvent(wx.EVT_KILL_FOCUS.typeId, panel.textCtrlUinter.GetId())
        event.SetEventObject(panel.textCtrlUinter)
        panel.onKillFocus(event)
        panel.textCtrlMoleculeAtoms.SetValue("1:2")
        panel._focusedText = "all"
        panel.onMoleculeAtoms(wx.FocusEvent(wx.EVT_KILL_FOCUS.typeId, panel.textCtrlMoleculeAtoms.GetId()))
        panel.textCtrlUintraConstraint.SetValue("@1")
        panel._focusedText = ""
        event = wx.FocusEvent(wx.EVT_KILL_FOCUS.typeId, panel.textCtrlUintraConstraint.GetId())
        event.SetEventObject(panel.textCtrlUintraConstraint)
        panel.onMolecularConstraint(event)

        self.assertTrue(structure.hasMolecularMode())
        self.assertEqual(0.002, structure.getvar("uintra"))
        self.assertEqual(0.02, structure.getvar("uinter"))
        self.assertEqual("1:2", structure.getMoleculeAtoms())
        self.assertEqual("@1", panel.constraints["uintra"].formula)
        return

    def test_onCellRightClick(self):
        "check right-click handling over the atoms grid."
        # disable modal gridAtoms.PopupMenu
        ga = self.panel.gridAtoms
        ga.PopupMenu = lambda menu, pos: None
        try:
            with overrideclipboard():
                clickcell(ga, "right", 0, 1)
        finally:
            del ga.PopupMenu
        self.assertIsNotNone(self.panel.insertID)
        return


# End of class TestPhaseConfigurePanel

# ----------------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
