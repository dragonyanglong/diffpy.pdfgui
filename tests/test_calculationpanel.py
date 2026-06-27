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
"""Unit tests for Calculation panel."""

import unittest

import wx
from testutils import GUITestCase, datafile

from diffpy.pdfgui.gui.mainframe import MainFrame


class _TextCtrlEvent(object):
    def __init__(self, textctrl):
        self.textctrl = textctrl

    def GetEventObject(self):
        return self.textctrl

    def Skip(self):
        return


class TestCalculationPanel(GUITestCase):
    @classmethod
    def setUpClass(cls):
        GUITestCase.setUpClass()
        cls.app = wx.App()
        cls.frame = MainFrame(None, -1, "")
        tree = cls.frame.treeCtrlMain
        fit = tree.AddFit("Fit")
        tree.AddPhase(fit, "Ni.stru", filename=datafile("Ni.stru"))
        calc = tree.AddCalc(fit, "Calculation 1")
        cls.frame.makeTreeSelection(calc)
        return

    @classmethod
    def tearDownClass(cls):
        cls.frame.Close()
        cls.app.Destroy()
        GUITestCase.tearDownClass()
        return

    def setUp(self):
        self.panel = self.frame.rightPanel
        return

    def _selectcalculator(self, selection):
        "select specified item in calculator type radio box"
        rbxid = self.panel.radioBoxPctype.Id
        self.panel.radioBoxPctype.SetSelection(selection)
        e = wx.CommandEvent(wx.EVT_RADIOBOX.typeId, rbxid)
        e.SetInt(selection)
        self.panel.ProcessEvent(e)
        return

    def test_onPctype(self):
        "check CalculationPanel.onPctype method"
        self.panel.calculation.qmax = 0.0
        self.panel.textCtrlQmax.SetValue("0.0")
        self._selectcalculator(1)
        self.assertEqual("DPC", self.panel.calculation.pctype)
        self.assertEqual(0.0, self.panel.calculation.qmax)
        self.assertEqual("0.0", self.panel.textCtrlQmax.GetValue())
        self._selectcalculator(0)
        self.assertEqual("PC", self.panel.calculation.pctype)
        return

    def test_numeric_textctrl_widths(self):
        "check CalculationPanel numeric text boxes use uniform width"
        widths = {getattr(self.panel, name).GetMinSize().width for name in self.panel.ctrlMap.values()}
        self.assertEqual({self.panel.NUMERIC_TEXTCTRL_SIZE[0]}, widths)
        return

    def test_qmin_textctrl_updates_calculation(self):
        "check CalculationPanel records Qmin edits"
        self.panel.textCtrlQmin.SetValue("1.25")
        self.panel.onKillFocus(_TextCtrlEvent(self.panel.textCtrlQmin))
        self.assertEqual(1.25, self.panel.calculation.qmin)
        return

    def test_xyz_calculation_defaults_to_debye_but_allows_pdf(self):
        "check xyz calculation default and calculator type radio behavior"
        tree = self.frame.treeCtrlMain
        fit = tree.AddFit("XYZ Fit")
        tree.AddPhase(fit, "CdSe.xyz", filename=datafile("CdSe.xyz"))
        calc = tree.AddCalc(fit, "Calculation 1")
        tree.UnselectAll()
        self.frame.makeTreeSelection(calc)
        panel = self.frame.rightPanel

        self.assertEqual("DPC", panel.calculation.pctype)
        self.assertEqual(1, panel.radioBoxPctype.GetSelection())
        rbxid = panel.radioBoxPctype.Id
        panel.radioBoxPctype.SetSelection(0)
        e = wx.CommandEvent(wx.EVT_RADIOBOX.typeId, rbxid)
        e.SetInt(0)
        panel.ProcessEvent(e)
        self.assertEqual("PC", panel.calculation.pctype)
        return


if __name__ == "__main__":
    unittest.main()

# End of file
