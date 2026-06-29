#!/usr/bin/env python
##############################################################################
#
# PDFgui            by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2006 trustees of the Michigan State University.
#                   All rights reserved.
#
# See AUTHORS.txt for license information.
#
##############################################################################
"""Panel for molecular PDF phase settings."""

import wx

from diffpy.pdfgui.control.constraint import Constraint
from diffpy.pdfgui.gui.pdfpanel import PDFPanel
from diffpy.pdfgui.gui.phasepanelutils import float2str
from diffpy.pdfgui.gui.wxextensions.textctrlutils import textCtrlAsGridCell
from diffpy.pdfgui.gui.wxextensions.validators import FLOAT_ONLY, TextValidator


class PhaseMolecularPanel(wx.Panel, PDFPanel):
    """Panel for molecular PDF options of a phase."""

    NUMERIC_TEXTCTRL_SIZE = (90, -1)

    def __init__(self, *args, **kwds):
        PDFPanel.__init__(self)
        kwds["style"] = kwds.get("style", 0) | wx.TAB_TRAVERSAL
        wx.Panel.__init__(self, *args, **kwds)

        sizerMain = wx.BoxSizer(wx.VERTICAL)

        sizerPanelName = wx.StaticBoxSizer(wx.StaticBox(self, wx.ID_ANY, ""), wx.HORIZONTAL)
        sizerMain.Add(sizerPanelName, 0, wx.EXPAND | wx.LEFT | wx.RIGHT, 5)

        self.labelPanelName = wx.StaticText(self, wx.ID_ANY, "Molecular PDF")
        self.labelPanelName.SetFont(
            wx.Font(18, wx.FONTFAMILY_DEFAULT, wx.FONTSTYLE_NORMAL, wx.FONTWEIGHT_BOLD, 0, "")
        )
        sizerPanelName.Add(self.labelPanelName, 0, wx.ALIGN_CENTER_VERTICAL | wx.LEFT | wx.RIGHT, 5)

        sizerSettings = wx.StaticBoxSizer(wx.StaticBox(self, wx.ID_ANY, ""), wx.VERTICAL)
        sizerMain.Add(sizerSettings, 0, wx.EXPAND | wx.LEFT | wx.RIGHT, 5)

        gridSettings = wx.FlexGridSizer(0, 4, 0, 0)
        sizerSettings.Add(gridSettings, 0, wx.EXPAND, 0)

        self.labelMolecularMode = wx.StaticText(self, wx.ID_ANY, "Enabled")
        gridSettings.Add(self.labelMolecularMode, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALIGN_RIGHT | wx.ALL, 5)
        self.checkBoxMolecularMode = wx.CheckBox(self, wx.ID_ANY, "")
        gridSettings.Add(self.checkBoxMolecularMode, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 0)
        gridSettings.Add((20, 10), 0, 0, 0)
        gridSettings.Add((20, 10), 0, 0, 0)

        self.labelUintra = wx.StaticText(self, wx.ID_ANY, "Uintra")
        gridSettings.Add(self.labelUintra, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALIGN_RIGHT | wx.ALL, 5)
        self.textCtrlUintra = wx.TextCtrl(self, wx.ID_ANY, "", style=wx.TE_PROCESS_ENTER)
        gridSettings.Add(self.textCtrlUintra, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 0)

        self.labelUinter = wx.StaticText(self, wx.ID_ANY, "Uinter")
        gridSettings.Add(self.labelUinter, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALIGN_RIGHT | wx.ALL, 5)
        self.textCtrlUinter = wx.TextCtrl(self, wx.ID_ANY, "", style=wx.TE_PROCESS_ENTER)
        gridSettings.Add(self.textCtrlUinter, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 0)

        self.labelMoleculeAtoms = wx.StaticText(self, wx.ID_ANY, "Molecule atoms")
        gridSettings.Add(self.labelMoleculeAtoms, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALIGN_RIGHT | wx.ALL, 5)
        self.textCtrlMoleculeAtoms = wx.TextCtrl(self, wx.ID_ANY, "all", style=wx.TE_PROCESS_ENTER)
        self.textCtrlMoleculeAtoms.SetMinSize((240, -1))
        gridSettings.Add(self.textCtrlMoleculeAtoms, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 0)
        gridSettings.Add((20, 10), 0, 0, 0)
        gridSettings.Add((20, 10), 0, 0, 0)

        sizerConstraints = wx.StaticBoxSizer(wx.StaticBox(self, wx.ID_ANY, ""), wx.VERTICAL)
        sizerMain.Add(sizerConstraints, 0, wx.EXPAND | wx.LEFT | wx.RIGHT, 5)

        gridConstraints = wx.FlexGridSizer(0, 4, 0, 0)
        sizerConstraints.Add(gridConstraints, 0, wx.EXPAND, 0)

        self.labelUintraConstraint = wx.StaticText(self, wx.ID_ANY, "Uintra constraint")
        gridConstraints.Add(self.labelUintraConstraint, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALIGN_RIGHT | wx.ALL, 5)
        self.textCtrlUintraConstraint = wx.TextCtrl(self, wx.ID_ANY, "", style=wx.TE_PROCESS_ENTER)
        gridConstraints.Add(self.textCtrlUintraConstraint, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 0)

        self.labelUinterConstraint = wx.StaticText(self, wx.ID_ANY, "Uinter constraint")
        gridConstraints.Add(self.labelUinterConstraint, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALIGN_RIGHT | wx.ALL, 5)
        self.textCtrlUinterConstraint = wx.TextCtrl(self, wx.ID_ANY, "", style=wx.TE_PROCESS_ENTER)
        gridConstraints.Add(self.textCtrlUinterConstraint, 0, wx.ALIGN_CENTER_VERTICAL | wx.ALL, 0)

        sizerMain.Add((450, 10), 1, wx.EXPAND, 0)
        self.SetSizer(sizerMain)
        sizerMain.Fit(self)
        self.Layout()

        self.__customProperties()

    def __customProperties(self):
        """Custom properties for the panel."""
        self.structure = None
        self.constraints = {}
        self.results = None
        self._focusedText = None
        self._numericTextCtrls = ("textCtrlUintra", "textCtrlUinter")
        self._constraintTextCtrls = {
            "textCtrlUintraConstraint": "uintra",
            "textCtrlUinterConstraint": "uinter",
        }
        for tname in self._numericTextCtrls:
            textctrl = getattr(self, tname)
            textctrl.SetMinSize(self.NUMERIC_TEXTCTRL_SIZE)
            textctrl.SetValidator(TextValidator(FLOAT_ONLY))
            textctrl.Bind(wx.EVT_SET_FOCUS, self.onSetFocus)
            textctrl.Bind(wx.EVT_KILL_FOCUS, self.onKillFocus)
            textctrl.Bind(wx.EVT_KEY_DOWN, self.onTextCtrlKey)
        for tname in self._constraintTextCtrls:
            textctrl = getattr(self, tname)
            textctrl.SetMinSize((140, -1))
            textctrl.Bind(wx.EVT_SET_FOCUS, self.onSetFocus)
            textctrl.Bind(wx.EVT_KILL_FOCUS, self.onConstraint)
            textctrl.Bind(wx.EVT_KEY_DOWN, self.onTextCtrlKey)
        self.textCtrlMoleculeAtoms.Bind(wx.EVT_SET_FOCUS, self.onSetFocus)
        self.textCtrlMoleculeAtoms.Bind(wx.EVT_KILL_FOCUS, self.onMoleculeAtoms)
        self.textCtrlMoleculeAtoms.Bind(wx.EVT_KEY_DOWN, self.onTextCtrlKey)
        self.checkBoxMolecularMode.Bind(wx.EVT_CHECKBOX, self.onMolecularMode)
        self._setToolTips()
        return

    onTextCtrlKey = textCtrlAsGridCell

    def _setToolTips(self):
        """Set tooltips for molecular controls."""
        tips = {
            "checkBoxMolecularMode": "Use molecular PDF intra/inter broadening for this phase",
            "textCtrlUintra": "Isotropic ADP for intramolecular distances",
            "textCtrlUinter": "Isotropic ADP for intermolecular distances",
            "textCtrlMoleculeAtoms": "Atoms that define one molecule, for example all or 1:18",
            "textCtrlUintraConstraint": "Optional refinement formula, for example @1",
            "textCtrlUinterConstraint": "Optional refinement formula, for example @2",
        }
        for name, tip in tips.items():
            getattr(self, name).SetToolTip(tip)
        return

    def _cache(self):
        """Cache current state for comparison."""
        pass

    def refresh(self):
        """Refresh widgets on the panel."""
        if self.structure is None:
            return
        self.checkBoxMolecularMode.SetValue(self.structure.hasMolecularMode())
        self.textCtrlUintra.SetValue(float2str(self.structure.pdffit.get("uintra", 0.001)))
        self.textCtrlUinter.SetValue(float2str(self.structure.pdffit.get("uinter", 0.01)))
        self.textCtrlMoleculeAtoms.SetValue(self.structure.getMoleculeAtoms())
        uintra_constraint = self.constraints.get("uintra")
        uinter_constraint = self.constraints.get("uinter")
        self.textCtrlUintraConstraint.SetValue(uintra_constraint.formula if uintra_constraint else "")
        self.textCtrlUinterConstraint.SetValue(uinter_constraint.formula if uinter_constraint else "")
        return

    def onSetFocus(self, event):
        """Save focused text before editing."""
        self._focusedText = event.GetEventObject().GetValue()
        event.Skip()
        return

    def onKillFocus(self, event):
        """Store changed molecular numeric values."""
        if not self.mainFrame or self.structure is None:
            return
        textctrl = event.GetEventObject()
        value = textctrl.GetValue()
        if value != self._focusedText:
            if textctrl is self.textCtrlUintra:
                self.structure.setvar("uintra", value)
            elif textctrl is self.textCtrlUinter:
                self.structure.setvar("uinter", value)
            self.mainFrame.needsSave()
            self.refresh()
        self._focusedText = None
        event.Skip()
        return

    def onMolecularMode(self, event):
        """Enable or disable molecular PDF mode."""
        if self.mainFrame and self.structure is not None:
            self.structure.setMolecularMode(self.checkBoxMolecularMode.GetValue())
            self.mainFrame.needsSave()
        event.Skip()
        return

    def onMoleculeAtoms(self, event):
        """Validate and store molecule atom selection."""
        if not self.mainFrame or self.structure is None:
            return
        value = self.textCtrlMoleculeAtoms.GetValue()
        if value != self._focusedText:
            self.structure.setMoleculeAtoms(value)
            self.mainFrame.needsSave()
            self.refresh()
        self._focusedText = None
        event.Skip()
        return

    def onConstraint(self, event):
        """Store changed molecular constraints."""
        if not self.mainFrame:
            return
        textctrl = event.GetEventObject()
        value = textctrl.GetValue()
        if value != self._focusedText:
            var = None
            for name, key in self._constraintTextCtrls.items():
                if textctrl is getattr(self, name):
                    var = key
                    break
            if value.strip():
                self.constraints[var] = Constraint(value.strip())
            else:
                self.constraints.pop(var, None)
            self.mainFrame.needsSave()
            self.refresh()
        self._focusedText = None
        event.Skip()
        return
