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
"""End-to-end tests for molecular PDF calculation and refinement."""

from collections import Counter

import numpy
import pytest
from testutils import datafile

from diffpy.pdfgui.control.constraint import Constraint
from diffpy.pdfgui.control.molecularpdf import extractMolecule, findMoleculeComponents
from diffpy.pdfgui.control.pdfguicontrol import PDFGuiControl


MOLECULAR_CASES = [
    {
        "name": "C6H6",
        "cif": "molecular/C6H6.cif",
        "gr": "molecular/C6H6_molecular.gr",
        "molecule_atoms": "1:6,25:30",
        "uintra": 0.0015,
        "uinter": 0.018,
    },
    {
        "name": "Naphthalene",
        "cif": "molecular/Naphthalene.cif",
        "gr": "molecular/Naphthalene_molecular.gr",
        "molecule_atoms": "1:10,21:28",
        "uintra": 0.0018,
        "uinter": 0.022,
    },
    {
        "name": "Anthracene",
        "cif": "molecular/Anthracene.cif",
        "gr": "molecular/Anthracene_molecular.gr",
        "molecule_atoms": "1:14,29:38",
        "uintra": 0.0020,
        "uinter": 0.026,
    },
]


def _configure_molecular_phase(structure, case):
    structure.setMolecularMode(True)
    structure.setMoleculeAtoms(case["molecule_atoms"])
    structure.setvar("uintra", case["uintra"])
    structure.setvar("uinter", case["uinter"])
    return


def _configure_pdf_settings(obj):
    obj.qmax = 25.0
    obj.qdamp = 0.02
    obj.qbroad = 0.0
    return


def test_extract_molecule_detects_one_benzene_from_c6h6_crystal():
    """Check automatic molecule extraction returns one complete benzene."""
    control = PDFGuiControl()
    fit = control.newFitting("C6H6 molecule extraction")
    structure = control.loadStructure(fit, datafile("molecular/C6H6.cif"))

    components = findMoleculeComponents(structure)
    molecule, indices = extractMolecule(structure)

    assert len(components) == 4
    assert [len(component) for component in components] == [12, 12, 12, 12]
    assert indices == components[0]
    assert len(molecule) == 12
    assert Counter(atom.element for atom in molecule) == {"C": 6, "H": 6}
    assert _bond_count(molecule, "C", "C", 1.20, 1.55) == 6
    assert _bond_count(molecule, "C", "H", 0.90, 1.20) == 6


def _bond_count(struc, element1, element2, dmin, dmax):
    """Return pair count for atom elements within a distance window."""
    count = 0
    for idx1, atom1 in enumerate(struc[:-1]):
        for atom2 in struc[idx1 + 1 :]:
            elements = {atom1.element, atom2.element}
            if elements != {element1, element2}:
                continue
            delta = numpy.array(atom2.xyz) - numpy.array(atom1.xyz)
            distance = numpy.linalg.norm(struc.lattice.cartesian(delta))
            if dmin <= distance <= dmax:
                count += 1
    return count


@pytest.mark.parametrize("case", MOLECULAR_CASES, ids=[case["name"] for case in MOLECULAR_CASES])
def test_molecular_calculation_reproduces_synthetic_test_data(case):
    """Check molecular calculation can reproduce stored organic-crystal PDFs."""
    control = PDFGuiControl()
    fit = control.newFitting(case["name"] + " calculation")
    structure = control.loadStructure(fit, datafile(case["cif"]))
    _configure_molecular_phase(structure, case)
    calc = control.newCalculation(fit, case["name"] + " calculation")
    _configure_pdf_settings(calc)
    calc.setRGrid(0.5, 0.05, 12.0)
    dataset = control.loadDataset(fit, datafile(case["gr"]))

    calc.calculate()

    assert len(calc.rcalc) == len(dataset.robs)
    assert len(calc.molecular_components[structure.name]["Ginter"]) == len(calc.Gcalc)
    assert max(abs(r1 - r2) for r1, r2 in zip(calc.rcalc, dataset.robs)) < 1e-10
    assert max(abs(g1 - g2) for g1, g2 in zip(calc.Gcalc, dataset.Gobs)) < 5e-5


@pytest.mark.parametrize("case", MOLECULAR_CASES, ids=[case["name"] for case in MOLECULAR_CASES])
def test_molecular_refinement_recovers_synthetic_u_parameters(case):
    """Check molecular fits refine Uintra/Uinter from an initial CIF."""
    control = PDFGuiControl()
    fitting = control.newFitting(case["name"] + " molecular fit")
    structure = control.loadStructure(fitting, datafile(case["cif"]))
    dataset = control.loadDataset(fitting, datafile(case["gr"]))
    _configure_molecular_phase(structure, case)
    structure.setvar("uintra", 0.006)
    structure.setvar("uinter", 0.045)
    structure.constraints["uintra"] = Constraint("@1")
    structure.constraints["uinter"] = Constraint("@2")
    _configure_pdf_settings(dataset)
    dataset.fitrmin = 0.8
    dataset.fitrmax = 11.5

    fitting.updateParameters()
    fitting.parameters[1].setInitial(0.006)
    fitting.parameters[2].setInitial(0.045)
    fitting.getServer()
    fitting.configure()

    assert fitting.refine_step() is True

    assert fitting.rw < 0.02
    assert fitting.parameters[1].refined == pytest.approx(case["uintra"], abs=2e-4)
    assert fitting.parameters[2].refined == pytest.approx(case["uinter"], abs=5e-4)
    assert structure.refined.getvar("uintra") == pytest.approx(fitting.parameters[1].refined)
    assert structure.refined.getvar("uinter") == pytest.approx(fitting.parameters[2].refined)
