#!/usr/bin/env python
"""Fit-level configuration panel for molecular PDF refinements."""

import wx
import wx.grid

from diffpy.pdfgui.control.constraint import Constraint
from diffpy.pdfgui.gui.pdfpanel import PDFPanel
from diffpy.pdfgui.gui.wxextensions.autowidthlabelsgrid import AutoWidthLabelsGrid


class FitMolecularConfigurePanel(wx.Panel, PDFPanel):
    """Configure molecular PDF settings for phases in one fit."""

    COLUMNS = (
        "Phase",
        "Molecule atoms",
        "Uintra",
        "Uinter",
        "Uintra constraint",
        "Uinter constraint",
    )

    def __init__(self, *args, **kwds):
        PDFPanel.__init__(self)
        kwds["style"] = kwds.get("style", 0) | wx.TAB_TRAVERSAL
        wx.Panel.__init__(self, *args, **kwds)
        self.labelPanelName = wx.StaticText(self, wx.ID_ANY, "Molecular Fit Configuration")
        self.gridPhases = AutoWidthLabelsGrid(self, wx.ID_ANY, size=(1, 1))
        self.fit = None
        self.mainFrame = None
        self._focusedText = None
        self._refreshing = False

        self.__set_properties()
        self.__do_layout()

        self.Bind(wx.grid.EVT_GRID_CMD_EDITOR_SHOWN, self.onEditorShown, self.gridPhases)
        self.Bind(wx.grid.EVT_GRID_CMD_CELL_CHANGED, self.onCellChange, self.gridPhases)
        return

    def __set_properties(self):
        self.labelPanelName.SetFont(
            wx.Font(
                18,
                wx.FONTFAMILY_DEFAULT,
                wx.FONTSTYLE_NORMAL,
                wx.FONTWEIGHT_BOLD,
                0,
                "",
            )
        )
        self.gridPhases.CreateGrid(0, len(self.COLUMNS))
        self.gridPhases.EnableDragRowSize(0)
        for idx, label in enumerate(self.COLUMNS):
            self.gridPhases.SetColLabelValue(idx, label)
        self.gridPhases.SetColSize(1, 160)
        self.gridPhases.SetColSize(4, 150)
        self.gridPhases.SetColSize(5, 150)
        return

    def __do_layout(self):
        sizer = wx.BoxSizer(wx.VERTICAL)
        header = wx.StaticBoxSizer(wx.StaticBox(self, wx.ID_ANY, ""), wx.HORIZONTAL)
        header.Add(self.labelPanelName, 0, wx.ALL, 5)
        sizer.Add(header, 0, wx.ALL | wx.EXPAND, 5)
        sizer.Add(self.gridPhases, 1, wx.ALL | wx.EXPAND, 5)
        self.SetSizer(sizer)
        sizer.Fit(self)
        self.Layout()
        return

    def refresh(self):
        """Refresh the molecular phase settings table."""
        self._refreshing = True
        try:
            strucs = list(getattr(self.fit, "strucs", []))
            nrows = self.gridPhases.GetNumberRows()
            self.gridPhases.BeginBatch()
            if len(strucs) > nrows:
                self.gridPhases.InsertRows(numRows=len(strucs) - nrows)
            elif len(strucs) < nrows:
                self.gridPhases.DeleteRows(numRows=nrows - len(strucs))
            self.gridPhases.ClearGrid()
            for row, struc in enumerate(strucs):
                if not struc.hasMolecularMode():
                    struc.setMolecularMode(True)
                self._fillRow(row, struc)
            self.gridPhases.AutosizeLabels()
            self.gridPhases.AutoSizeColumns()
            self.gridPhases.EndBatch()
        finally:
            self._refreshing = False
        return

    def _fillRow(self, row, struc):
        """Fill one phase row."""
        self.gridPhases.SetCellValue(row, 0, struc.name)
        self.gridPhases.SetReadOnly(row, 0, True)
        self.gridPhases.SetCellValue(row, 1, struc.getMoleculeAtoms())
        self.gridPhases.SetCellValue(row, 2, str(struc.getvar("uintra")))
        self.gridPhases.SetCellValue(row, 3, str(struc.getvar("uinter")))
        uintra = struc.constraints.get("uintra")
        uinter = struc.constraints.get("uinter")
        self.gridPhases.SetCellValue(row, 4, uintra.formula if uintra else "")
        self.gridPhases.SetCellValue(row, 5, uinter.formula if uinter else "")
        return

    def onEditorShown(self, event):
        """Remember the previous cell text."""
        self._focusedText = self.gridPhases.GetCellValue(event.GetRow(), event.GetCol())
        event.Skip()
        return

    def onCellChange(self, event):
        """Store edited molecular settings."""
        if self._refreshing:
            event.Skip()
            return
        row = event.GetRow()
        col = event.GetCol()
        if self.fit is None or not 0 <= row < len(self.fit.strucs):
            event.Skip()
            return
        struc = self.fit.strucs[row]
        value = self.gridPhases.GetCellValue(row, col).strip()
        try:
            if col == 1:
                struc.setMoleculeAtoms(value)
            elif col == 2:
                struc.setvar("uintra", float(value))
            elif col == 3:
                struc.setvar("uinter", float(value))
            elif col == 4:
                self._setConstraint(struc, "uintra", value)
            elif col == 5:
                self._setConstraint(struc, "uinter", value)
            if self.mainFrame is not None:
                self.mainFrame.needsSave()
        except Exception:
            if self._focusedText is not None:
                self.gridPhases.SetCellValue(row, col, self._focusedText)
            raise
        finally:
            self._focusedText = None
            event.Skip()
        return

    def _setConstraint(self, struc, key, formula):
        """Set or clear one molecular ADP constraint."""
        if formula:
            struc.constraints[key] = Constraint(formula)
        else:
            struc.constraints.pop(key, None)
        return


# End of class FitMolecularConfigurePanel
