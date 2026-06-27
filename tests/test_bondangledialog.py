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
"""Unit tests for class BondAngleDialog."""

import unittest

import wx
from testutils import GUITestCase

from diffpy.pdfgui.gui.bondangledialog import BondAngleDialog


class TestBondAngleDialog(GUITestCase):
    def setUp(self):
        self.app = wx.App()
        self.dialog = BondAngleDialog(None)
        return

    def tearDown(self):
        self.dialog.Close()
        self.app.Destroy()
        return

    def test_dialog_starts(self):
        "check BondAngleDialog can be constructed"
        self.assertEqual("Calculate Bond Angles", self.dialog.GetTitle())
        return


if __name__ == "__main__":
    unittest.main()

# End of file
