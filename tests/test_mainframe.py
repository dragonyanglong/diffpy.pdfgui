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

from diffpy.pdfgui.gui import wxcompat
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

    def test_classic_wx_layout_smoke(self):
        "Check that newer wxPython keeps PDFgui's classic startup layout."
        self.assertEqual("PDFgui2", self.frame.GetTitle())

        toolbar = self.frame.GetToolBar()
        self.assertIsNotNone(toolbar)
        self.assertTrue(toolbar.IsShown())
        self.assertGreaterEqual(toolbar.GetToolsCount(), 6)
        if wx.Platform == "__WXMAC__":
            self.assertEqual(1, wxcompat.get_system_option_int("mac.toolbar.no-native"))

        snapshot = wxcompat.pane_layout_snapshot(self.frame)
        self.assertTrue(snapshot["treeCtrlMain"]["shown"])
        self.assertTrue(snapshot["plotPanel"]["shown"])
        self.assertTrue(snapshot["outputPanel"]["shown"])
        self.assertTrue(snapshot["welcome"]["shown"])
        self.assertEqual("Fit Tree", snapshot["treeCtrlMain"]["caption"])
        self.assertEqual("Plot Control", snapshot["plotPanel"]["caption"])
        self.assertEqual("CMI Output", snapshot["outputPanel"]["caption"])
        self.assertEqual(wx.aui.AUI_DOCK_LEFT, snapshot["treeCtrlMain"]["direction"])
        self.assertEqual(wx.aui.AUI_DOCK_LEFT, snapshot["plotPanel"]["direction"])
        self.assertEqual(wx.aui.AUI_DOCK_BOTTOM, snapshot["outputPanel"]["direction"])
        return


# End of class TestMainFrame

# ----------------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
