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
"""Unit tests for DataSet panels."""

import unittest

import wx
from testutils import GUITestCase, datafile, tooltiptext

from diffpy.pdfgui.gui.mainframe import MainFrame

# ----------------------------------------------------------------------------


class _TextCtrlEvent(object):
    def __init__(self, textctrl):
        self.textctrl = textctrl

    def GetEventObject(self):
        return self.textctrl

    def Skip(self):
        return


class TestDataSetPanel(GUITestCase):
    @classmethod
    def setUpClass(cls):
        GUITestCase.setUpClass()
        GUITestCase.setCmdArgs([datafile("lcmo.ddp")])
        cls.app = wx.App()
        cls.frame = MainFrame(None, -1, "")
        tree = cls.frame.treeCtrlMain
        fits = tree.GetChildren(tree.root)
        dsids = tree.GetDataSets(fits[0])
        cls.frame.makeTreeSelection(dsids[0])
        return

    @classmethod
    def tearDownClass(cls):
        cls.frame.Close()
        cls.app.Destroy()
        GUITestCase.tearDownClass()
        return

    def setUp(self):
        self.pconfigure = self.frame.rightPanel.configurePanel
        self.pconstraints = self.frame.rightPanel.constraintPanel
        self.presults = self.frame.rightPanel.resultsPanel
        return

    def _selectpage(self, page):
        nb = self.frame.rightPanel.dataSetNotebook
        nb.SetSelection(page)
        return

    def _selectsampling(self, selection):
        "select specified item in sampling radio box"
        rbxid = self.pconfigure.radioBoxSampling.Id
        self.pconfigure.radioBoxSampling.SetSelection(selection)
        e = wx.CommandEvent(wx.EVT_RADIOBOX.typeId, rbxid)
        e.SetInt(selection)
        self.pconfigure.ProcessEvent(e)
        return

    def _selectcalculator(self, selection):
        "select specified item in calculator type radio box"
        rbxid = self.pconfigure.radioBoxPctype.Id
        self.pconfigure.radioBoxPctype.SetSelection(selection)
        e = wx.CommandEvent(wx.EVT_RADIOBOX.typeId, rbxid)
        e.SetInt(selection)
        self.pconfigure.ProcessEvent(e)
        return

    def test_refreshSelectedPage(self):
        "check DataSetPanel.refreshSelectedPage method"
        # cover all if branches in refreshSelectedPage
        self._selectpage(2)
        return

    def test_restrictConstrainedParameters(self):
        "check DataSetConfigurePanel.restrictConstrainedParameters method"
        self._selectpage(0)
        panel = self.pconfigure
        self.assertFalse(panel.textCtrlScaleFactor.IsEditable())
        self.assertTrue(panel.textCtrlQbroad.IsEditable())
        self.assertEqual("@100", tooltiptext(panel.textCtrlScaleFactor))
        return

    def test_configure_numeric_textctrl_widths(self):
        "check DataSetConfigurePanel numeric text boxes use uniform width"
        self._selectpage(0)
        panel = self.pconfigure
        names = set(panel.ctrlMap.values())
        names.update(["textCtrlDataStep", "textCtrlFitStep", "textCtrlQmax", "textCtrlQmin"])
        widths = {getattr(panel, name).GetMinSize().width for name in names}
        self.assertEqual({panel.NUMERIC_TEXTCTRL_SIZE[0]}, widths)
        return

    def test_constraint_numeric_textctrl_widths(self):
        "check DataSetConstraintPanel numeric text boxes use uniform width"
        self._selectpage(1)
        panel = self.pconstraints
        widths = {getattr(panel, name).GetMinSize().width for name in panel.ctrlMap.values()}
        self.assertEqual({panel.NUMERIC_TEXTCTRL_SIZE[0]}, widths)
        return

    def test_result_numeric_textctrl_widths(self):
        "check DataSetResultsPanel numeric text boxes use uniform width"
        self._selectpage(2)
        panel = self.presults
        widths = {getattr(panel, name).GetMinSize().width for name in panel.ctrlMap.values()}
        self.assertEqual({panel.NUMERIC_TEXTCTRL_SIZE[0]}, widths)
        return

    def test_onSampling(self):
        "check DataSetConfigurePanel.onSampling method"
        self._selectpage(0)
        panel = self.pconfigure
        self._selectsampling(0)
        self.assertEqual(0.04, panel.configuration.fitrstep)
        panel.textCtrlFitStep.SetValue("0.1")
        self._selectsampling(2)
        self.assertEqual(0.1, panel.configuration.fitrstep)
        self.assertEqual(32, panel.configuration.qmax)
        panel.textCtrlQmax.SetValue("27")
        e = wx.FocusEvent(wx.EVT_KILL_FOCUS.typeId, panel.textCtrlQmax.Id)
        panel.textCtrlQmax.ProcessEvent(e)
        self.assertEqual(27, panel.configuration.qmax)
        panel.textCtrlQmin.SetValue("1.5")
        panel.onLoseFocus(_TextCtrlEvent(panel.textCtrlQmin))
        self.assertEqual(1.5, panel.configuration.qmin)
        return

    def test_onPctype(self):
        "check DataSetConfigurePanel.onPctype method"
        self._selectpage(0)
        panel = self.pconfigure
        self._selectcalculator(1)
        self.assertEqual("DPC", panel.configuration.pctype)
        self._selectcalculator(0)
        self.assertEqual("PC", panel.configuration.pctype)
        return

    def test_setConstraintsData(self):
        "check DataSetConstraintPanel.setConstraintsData method"
        self._selectpage(1)
        panel = self.pconstraints
        self.assertEqual("@100", panel.textCtrlScaleFactor.GetValue())
        self.assertEqual("Data scale factor", tooltiptext(panel.textCtrlScaleFactor))
        return


# End of class TestDataSetPanel

# ----------------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()
