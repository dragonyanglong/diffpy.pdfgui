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
"""Unit tests for the MainFrame class."""

import unittest

import wx
from testutils import GUITestCase

from diffpy.pdfgui.gui.mainframe import MainFrame

# ----------------------------------------------------------------------------


class TestMainFrame(GUITestCase):
    @classmethod
    def setUpClass(cls):
        GUITestCase.setUpClass()
        cls.app = wx.App()
        cls.frame = MainFrame(None, -1, "")
        return

    @classmethod
    def tearDownClass(cls):
        cls.frame.Close()
        cls.app.Destroy()
        GUITestCase.tearDownClass()
        return

    def test_onRightClick(self):
        "check MainFrame.onRightClick method for context menu"
        # just instantiate the context menu
        # disable modal Frame.PopupMenu
        self.frame.PopupMenu = lambda menu, pos: None
        e = wx.MouseEvent(wx.EVT_RIGHT_DOWN.typeId)
        try:
            self.frame.treeCtrlMain.ProcessEvent(e)
        finally:
            del self.frame.PopupMenu
        self.assertIsNotNone(self.frame.PopupMenu)
        return

    def test_disableMainMenuItems(self):
        "cover MainFrame.disableMainMenuItems method."
        self.frame.disableMainMenuItems()
        return

    def test_toolbar_panel_is_visible(self):
        "check toolbar is docked as its own top panel"
        pane = self.frame.auiManager.GetPane("toolBarPanel")
        self.assertTrue(pane.IsOk())
        self.assertTrue(pane.IsShown())
        self.assertIs(self.frame.toolBar.GetParent(), self.frame.toolBarPanel)
        return

    def test_phases_menu_has_new_molecular_phase_second(self):
        "check Phases menu exposes New Molecular Phase as the second row"
        items = self.frame.phasesMenu.GetMenuItems()
        self.assertEqual("New Phase", items[0].GetItemLabelText())
        self.assertEqual("New Molecular Phase", items[1].GetItemLabelText())
        self.assertTrue(items[2].IsSeparator())
        return

    def test_disableSharedMenuItems_allows_popup_without_molecular_phase(self):
        "check shared menu handling works for older popup menu layouts"
        menu = wx.Menu()
        menu.Append(self.frame.newFitId, "New Fit")
        menu.Append(self.frame.newPhaseId, "Insert Phase")
        menu.Append(self.frame.newDataId, "Insert Data Set")
        menu.Append(self.frame.newCalcId, "Insert Calculation")
        menu.Append(self.frame.deleteId, "Delete")
        menu.Append(self.frame.copyId, "Copy")
        menu.Append(self.frame.pasteId, "Paste")
        menu.Append(self.frame.pasteLinkId, "Paste Linked Fit")

        self.frame.disableSharedMenuItems(menu)

        self.assertIsNone(menu.FindItemById(self.frame.newMolecularPhaseId))
        menu.Destroy()
        return

    def test_updateFittingOutput(self):
        "check MainFrame._updateFittingOutput method"
        class FittingOutput(object):
            cmiresults = "bond output\n"

        self.frame.outputPanel.clearText()
        self.frame._updateFittingOutput(FittingOutput)
        self.assertEqual("bond output\n", self.frame.outputPanel.outputTextCtrl.GetValue())
        self.assertIsNone(FittingOutput.cmiresults)
        return


# End of class TestMainFrame

# ----------------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
