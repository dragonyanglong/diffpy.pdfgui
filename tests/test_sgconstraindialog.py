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
"""Unit tests for space group constraint dialog."""

import unittest

import wx
from testutils import GUITestCase

from diffpy.pdfgui.gui.sgconstraindialog import SGConstrainDialog


class TestSGConstrainDialog(GUITestCase):
    @classmethod
    def setUpClass(cls):
        GUITestCase.setUpClass()
        cls.app = wx.App()
        return

    @classmethod
    def tearDownClass(cls):
        cls.app.Destroy()
        GUITestCase.tearDownClass()
        return

    def test_numeric_textctrl_widths(self):
        "check space group fields use configured widths"
        dlg = SGConstrainDialog(None)
        try:
            widths = {textctrl.GetMinSize().width for textctrl in dlg.textCtrls}
            self.assertEqual({dlg.NUMERIC_TEXTCTRL_SIZE[0]}, widths)
            self.assertEqual(dlg.SPACE_GROUP_COMBO_SIZE[0], dlg.sgComboBox.GetMinSize().width)
        finally:
            dlg.Destroy()
        return


if __name__ == "__main__":
    unittest.main()

# End of file
