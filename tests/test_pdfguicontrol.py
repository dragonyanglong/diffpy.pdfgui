#!/usr/bin/env python
##############################################################################
#
# PDFgui            by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2006 trustees of the Michigan State University.
#                   All rights reserved.
#
# File coded by:    Pavol Juhas
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE.txt for license information.
#
##############################################################################
"""Unit tests for pdfgui.control.pdfguicontrol.py."""


import os
import tempfile
import unittest

from testutils import datafile

from diffpy.pdfgui.control.pdfguicontrol import PDFGuiControl

# ----------------------------------------------------------------------------


class TestPDFGuiControl(unittest.TestCase):
    """Test methods of PDFGuiControl."""

    def setUp(self):
        self.control = PDFGuiControl()
        return

    def tearDown(self):
        del self.control
        return

    def test___init__(self):
        "check PDFGuiControl.__init__"
        self.assertEqual("", self.control.journal)
        self.assertIsNone(self.control.projfile)
        return

    def test_xyz_cartesian_marker_survives_project_roundtrip(self):
        "check xyz phase coordinate semantics survive save and load"
        fit = self.control.newFitting("fit")
        self.control.loadStructure(fit, datafile("CdSe.xyz"))
        fd, filename = tempfile.mkstemp(suffix=".ddp3")
        os.close(fd)
        try:
            self.control.save(filename)
            loaded = PDFGuiControl()
            loaded.load(filename)
            struc = loaded.fits[0].strucs[0]
            self.assertTrue(struc.hasCartesianCoordinates())
            self.assertEqual((1.0, 1.0, 1.0, 90.0, 90.0, 90.0), struc.lattice.abcABG())
            self.assertEqual([0.0, 3.0385, 3.0385], list(struc[0].xyz))
        finally:
            os.remove(filename)
        return


# End of class TestPDFGuiControl

# ----------------------------------------------------------------------------

if __name__ == "__main__":
    unittest.main()

# End of file
