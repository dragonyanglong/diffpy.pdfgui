#!/usr/bin/env python
##############################################################################
#
# diffpy.pdfgui     Complex Modeling Initiative
#                   (c) 2019 Brookhaven Science Associates,
#                   Brookhaven National Laboratory.
#                   All rights reserved.
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE.txt for license information.
#
##############################################################################
"""Unit tests for numeric text box widths in small GUI panels."""

import unittest

import wx
from testutils import GUITestCase

from diffpy.pdfgui.gui.plotpanel import PlotPanel
from diffpy.pdfgui.gui.rseriespanel import RSeriesPanel
from diffpy.pdfgui.gui.sgstructuredialog import SGStructureDialog


class TestMiscNumericWidths(GUITestCase):
    @classmethod
    def setUpClass(cls):
        GUITestCase.setUpClass()
        cls.app = wx.App()
        cls.frame = wx.Frame(None)
        return

    @classmethod
    def tearDownClass(cls):
        cls.frame.Close()
        cls.app.Destroy()
        GUITestCase.tearDownClass()
        return

    def test_sgstructure_offset_textctrl_widths(self):
        "check SGStructureDialog origin offset text boxes use uniform width"
        dlg = SGStructureDialog(None)
        try:
            widths = {textctrl.GetMinSize().width for textctrl in dlg.textCtrls}
            self.assertEqual({dlg.NUMERIC_TEXTCTRL_SIZE[0]}, widths)
        finally:
            dlg.Destroy()
        return

    def test_rseries_numeric_textctrl_widths(self):
        "check RSeriesPanel numeric text boxes use uniform width"
        panel = RSeriesPanel(self.frame)
        widths = {getattr(panel, name).GetMinSize().width for name in panel.ctrlMap.values()}
        self.assertEqual({panel.NUMERIC_TEXTCTRL_SIZE[0]}, widths)
        panel.Destroy()
        return

    def test_plot_offset_textctrl_width(self):
        "check PlotPanel offset text box uses standard numeric width"
        panel = PlotPanel(self.frame)
        self.assertEqual(panel.NUMERIC_TEXTCTRL_SIZE[0], panel.offsetTextCtrl.GetMinSize().width)
        panel.Destroy()
        return


if __name__ == "__main__":
    unittest.main()

# End of file
