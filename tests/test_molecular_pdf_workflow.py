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

import math
from collections import Counter

import numpy
import pytest
from testutils import datafile

from diffpy.pdfgui.control.constraint import Constraint
from diffpy.pdfgui.control.molecularpdf import extractMolecule, findMoleculeComponents, moleculeStructure
from diffpy.pdfgui.control.pdfguicontrol import PDFGuiControl


MOLECULAR_CASES = [
    {
        "name": "C6H6",
        "cif": "molecular/C6H6.cif",
        "gr": "molecular/C6H6_molecular.gr",
        "molecule_atoms": "all",
        "uintra": 0.0015,
        "uinter": 0.018,
    },
    {
        "name": "Naphthalene",
        "cif": "molecular/Naphthalene.cif",
        "gr": "molecular/Naphthalene_molecular.gr",
        "molecule_atoms": "all",
        "uintra": 0.0018,
        "uinter": 0.022,
    },
    {
        "name": "Anthracene",
        "cif": "molecular/Anthracene.cif",
        "gr": "molecular/Anthracene_molecular.gr",
        "molecule_atoms": "all",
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


def test_molecule_structure_uses_single_component_when_selection_has_whole_crystal():
    """Check molecular Gm/Gmprime use one molecule, not all selected molecules."""
    control = PDFGuiControl()
    fit = control.newFitting("C6H6 molecule selection")
    structure = control.loadStructure(fit, datafile("molecular/C6H6.cif"))
    structure.setMolecularMode(True)
    structure.setMoleculeAtoms("all")

    molecule, indices = moleculeStructure(structure, uiso=0.001)

    assert len(structure) == 48
    assert len(molecule) == 12
    assert len(indices) == 12
    assert Counter(atom.element for atom in molecule) == {"C": 6, "H": 6}


def test_exp_naphthalene_uses_asymmetric_unit_molecule_like_cmi_script():
    """Check symmetry-expanded CIFs use the original ASU as the molecule."""
    control = PDFGuiControl()
    fit = control.newFitting("exp naphthalene molecule extraction")
    structure = control.loadStructure(fit, datafile("molecular/exp_naphthalene.cif"))
    structure.setMolecularMode(True)
    structure.setMoleculeAtoms("all")

    molecule, indices = moleculeStructure(structure, uiso=0.001)

    assert len(structure) == 72
    assert len(molecule) == 18
    assert len(indices) == 18
    assert Counter(atom.element for atom in molecule) == {"C": 10, "H": 8}
    assert [idx + 1 for idx in indices[:5]] == [1, 5, 9, 13, 17]


def test_large_uinter_broadens_high_r_molecular_pdf_when_all_atoms_are_selected():
    """Check Uinter controls high-r intermolecular broadening for all selection."""
    narrow_inter = _calculate_c6h6_high_r_inter_amplitude(0.018)
    broad_inter = _calculate_c6h6_high_r_inter_amplitude(1.0)

    assert broad_inter < 0.1 * narrow_inter


def test_exp_naphthalene_molecular_calculation_matches_real_data_scale():
    """Check real naphthalene data can be calculated with molecular components."""
    control = PDFGuiControl()
    fit = control.newFitting("exp naphthalene calculation")
    structure = control.loadStructure(fit, datafile("molecular/exp_naphthalene.cif"))
    dataset = control.loadDataset(fit, datafile("molecular/exp_naphthalene.gr"))
    _configure_exp_naphthalene_structure(structure)
    calc = control.newCalculation(fit, "exp naphthalene calculation")
    _configure_exp_naphthalene_pdf(calc)
    calc.setRGrid(1.1, 0.01, 25.0)

    calc.calculate()

    components = calc.molecular_components[structure.name]
    assert set(components) == {"r", "Gm", "Gc", "Gmprime", "Ginter"}
    assert len(components["Gm"]) == len(calc.Gcalc)
    assert max(abs(g) for r, g in zip(components["r"], components["Gm"]) if r > 8.0) < 0.1
    assert _scaled_rw(dataset, calc) < 0.35


def test_molecular_calculation_ignores_pdfgui_correlated_motion_terms():
    """Check molecular calculation follows the standard CMI ADP-only protocol."""
    baseline = _calculate_c6h6_with_molecular_delta(0.0, 0.0)
    with_delta = _calculate_c6h6_with_molecular_delta(3.0, 3.0)

    assert max(abs(v1 - v2) for v1, v2 in zip(baseline, with_delta)) < 1e-12


def test_exp_naphthalene_molecular_fit_runs_against_real_data():
    """Check a short real-data molecular refinement is stable."""
    control = PDFGuiControl()
    fitting = control.newFitting("exp naphthalene molecular fit")
    structure = control.loadStructure(fitting, datafile("molecular/exp_naphthalene.cif"))
    dataset = control.loadDataset(fitting, datafile("molecular/exp_naphthalene.gr"))
    _configure_exp_naphthalene_structure(structure)
    structure.setvar("uinter", 0.1267)
    structure.constraints["uinter"] = Constraint("@1")
    dataset.constraints["dscale"] = Constraint("@2")
    _configure_exp_naphthalene_pdf(dataset)
    dataset.fitrmin = 1.1
    dataset.fitrmax = 8.0
    dataset.fitrstep = 0.04

    fitting.updateParameters()
    fitting.parameters[1].setInitial(0.1267)
    fitting.parameters[2].setInitial(0.08)
    fitting.getServer()
    fitting.configure()

    assert fitting.refine_step() is True

    assert fitting.rw < 0.30
    assert fitting.parameters[1].refined > 0.0
    assert fitting.parameters[2].refined > 0.0
    assert structure.refined.getvar("uinter") == pytest.approx(fitting.parameters[1].refined)


def test_molecular_fit_matches_calculation_when_all_atoms_are_selected(tmp_path):
    """Check fitting uses the same all-selection molecular PDF model as calculation."""
    datafile_path = tmp_path / "C6H6_all_molecular.gr"
    target_uintra = 0.0015
    target_uinter = 0.018
    control = PDFGuiControl()
    calc_fit = control.newFitting("C6H6 all-selection calculation")
    calc_structure = control.loadStructure(calc_fit, datafile("molecular/C6H6.cif"))
    calc_structure.setMolecularMode(True)
    calc_structure.setMoleculeAtoms("all")
    calc_structure.setvar("uintra", target_uintra)
    calc_structure.setvar("uinter", target_uinter)
    calc = control.newCalculation(calc_fit, "C6H6 all-selection calculation")
    _configure_pdf_settings(calc)
    calc.setRGrid(0.5, 0.05, 12.0)
    calc.calculate()
    calc.write(str(datafile_path))

    fit_control = PDFGuiControl()
    fitting = fit_control.newFitting("C6H6 all-selection molecular fit")
    structure = fit_control.loadStructure(fitting, datafile("molecular/C6H6.cif"))
    dataset = fit_control.loadDataset(fitting, str(datafile_path))
    structure.setMolecularMode(True)
    structure.setMoleculeAtoms("all")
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

    assert fitting.rw < 0.03
    assert fitting.parameters[1].refined == pytest.approx(target_uintra, abs=2e-4)
    assert fitting.parameters[2].refined == pytest.approx(target_uinter, abs=5e-4)


def _configure_exp_naphthalene_structure(structure):
    """Apply CMI-script-like molecular settings to experimental naphthalene."""
    structure.setMolecularMode(True)
    structure.setMoleculeAtoms("all")
    structure.setvar("uintra", 0.232 / (8 * math.pi**2))
    structure.setvar("uinter", 3.72 / (8 * math.pi**2))
    return


def _configure_exp_naphthalene_pdf(obj):
    """Apply PDF settings from the experimental naphthalene data reduction."""
    obj.qmax = 19.5
    obj.qdamp = 0.06
    obj.qbroad = 0.0
    return


def _scaled_rw(dataset, calc):
    """Return best-scale Rw between observed data and a calculation."""
    robs = numpy.array(dataset.robs)
    gobs = numpy.array(dataset.Gobs)
    rcalc = numpy.array(calc.rcalc)
    gcalc = numpy.array(calc.Gcalc)
    mask = (robs >= rcalc[0]) & (robs <= rcalc[-1])
    ginterp = numpy.interp(robs[mask], rcalc, gcalc)
    scale = numpy.dot(gobs[mask], ginterp) / numpy.dot(ginterp, ginterp)
    diff = gobs[mask] - scale * ginterp
    return (numpy.dot(diff, diff) / numpy.dot(gobs[mask], gobs[mask])) ** 0.5


def _calculate_c6h6_with_molecular_delta(delta1, delta2):
    """Return molecular C6H6 Gcalc with explicitly set delta parameters."""
    control = PDFGuiControl()
    fit = control.newFitting("C6H6 molecular delta check")
    structure = control.loadStructure(fit, datafile("molecular/C6H6.cif"))
    structure.setMolecularMode(True)
    structure.setMoleculeAtoms("all")
    structure.setvar("uintra", 0.0015)
    structure.setvar("uinter", 0.018)
    structure.setvar("delta1", delta1)
    structure.setvar("delta2", delta2)
    calc = control.newCalculation(fit, "C6H6 molecular delta check")
    _configure_pdf_settings(calc)
    calc.setRGrid(0.5, 0.05, 12.0)

    calc.calculate()

    return calc.Gcalc


def _calculate_c6h6_high_r_inter_amplitude(uinter):
    """Return high-r maximum absolute Ginter amplitude for C6H6."""
    control = PDFGuiControl()
    fit = control.newFitting("C6H6 high-r broadening")
    structure = control.loadStructure(fit, datafile("molecular/C6H6.cif"))
    structure.setMolecularMode(True)
    structure.setMoleculeAtoms("all")
    structure.setvar("uintra", 0.0015)
    structure.setvar("uinter", uinter)
    calc = control.newCalculation(fit, "C6H6 high-r broadening")
    _configure_pdf_settings(calc)
    calc.setRGrid(0.5, 0.05, 12.0)

    calc.calculate()

    component = calc.molecular_components[structure.name]
    return max(abs(g) for r, g in zip(component["r"], component["Ginter"]) if r >= 6.0)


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


@pytest.mark.parametrize("case", MOLECULAR_CASES, ids=[case["name"] for case in MOLECULAR_CASES])
def test_calculated_gr_can_be_refined_from_initial_cif(case, tmp_path):
    """Generate experimental data from CIF, then refine it from perturbed ADPs."""
    generated_gr = tmp_path / (case["name"] + "_roundtrip.gr")

    calc_control = PDFGuiControl()
    calc_fit = calc_control.newFitting(case["name"] + " roundtrip calculation")
    calc_structure = calc_control.loadStructure(calc_fit, datafile(case["cif"]))
    _configure_molecular_phase(calc_structure, case)
    calc = calc_control.newCalculation(calc_fit, case["name"] + " roundtrip calculation")
    _configure_pdf_settings(calc)
    calc.setRGrid(0.5, 0.05, 12.0)
    calc.calculate()
    calc.write(str(generated_gr))

    fit_control = PDFGuiControl()
    fitting = fit_control.newFitting(case["name"] + " roundtrip fit")
    structure = fit_control.loadStructure(fitting, datafile(case["cif"]))
    dataset = fit_control.loadDataset(fitting, str(generated_gr))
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
