#!/usr/bin/env python

"""Tests for the CMI-backed fitting workflow."""

import pytest
from testutils import datafile

from diffpy.pdfgui.control.constraint import Constraint
from diffpy.pdfgui.control.controlerrors import ControlValueError
from diffpy.pdfgui.control.fitting import Fitting
from diffpy.pdfgui.control.pdfguicontrol import PDFGuiControl


def make_ni_fit(name="fit"):
    control = PDFGuiControl()
    fitting = control.newFitting(name)
    structure = control.loadStructure(fitting, datafile("Ni.stru"))
    dataset = control.loadDataset(fitting, datafile("Ni_2-8.chi.gr"))
    return control, fitting, structure, dataset


def test_refine_step_populates_cmi_results_and_curves():
    _, fitting, structure, dataset = make_ni_fit("cmi-fit-results")
    structure.constraints["lat(1)"] = Constraint("@1")
    dataset.constraints["dscale"] = Constraint("@2")

    fitting.getServer()
    fitting.configure()
    assert sorted(fitting.parameters) == [1, 2]
    assert fitting.refine_step() is True

    assert fitting.fitStatus == Fitting.DONE
    assert fitting.step == 1
    assert fitting.rw == pytest.approx(dataset.crw[-1])
    assert len(dataset.rcalc) == len(dataset.Gcalc) == len(dataset.dGcalc) == len(dataset.crw)
    assert len(dataset.Gdiff) == len(dataset.Gcalc)
    assert dataset.refined["qdamp"] == pytest.approx(fitting.cmipdfgen.qdamp.value)
    assert dataset.refined["qbroad"] == pytest.approx(fitting.cmipdfgen.qbroad.value)
    assert dataset.refined["dscale"] == pytest.approx(fitting.parameters[2].refined)
    assert structure.refined is not None
    assert structure.refined.lattice.a == pytest.approx(fitting.parameters[1].refined)
    assert "CMI RESULTS" in fitting.cmiresults
    assert fitting.snapshots


def test_refine_step_supports_multiple_datasets():
    control, fitting, _, first_dataset = make_ni_fit("cmi-fit-multi-dataset")
    second_dataset = control.loadDataset(fitting, datafile("Ni_2-8.chi.gr"), name="second-dataset")
    second_dataset.constraints["dscale"] = Constraint("@1")

    fitting.getServer()
    fitting.configure()
    assert len(fitting._cmicontexts) == 2
    assert fitting.refine_step() is True

    assert len(first_dataset.Gcalc) == len(first_dataset.crw)
    assert len(second_dataset.Gcalc) == len(second_dataset.crw)
    assert second_dataset.refined["dscale"] == pytest.approx(fitting.parameters[1].refined)
    assert fitting.rw > 0.0
    assert fitting.snapshots[-1][fitting.dataNameDict[second_dataset._getStrId()]["Gcalc"]]


def test_refine_step_supports_multiple_phases():
    control, fitting, first_structure, dataset = make_ni_fit("cmi-fit-multi-phase")
    second_structure = control.loadStructure(fitting, datafile("Ni.stru"), name="Ni-second")
    first_structure.constraints["pscale"] = Constraint("@1")
    second_structure.constraints["pscale"] = Constraint("@2")

    fitting.getServer()
    fitting.configure()
    assert len(fitting._cmicontexts) == 1
    assert len(fitting._cmicontexts[0]["generators"]) == 2
    assert fitting.refine_step() is True

    assert len(dataset.Gcalc) == len(dataset.crw)
    assert first_structure.refined.getvar("pscale") == pytest.approx(fitting.parameters[1].refined)
    assert second_structure.refined.getvar("pscale") == pytest.approx(fitting.parameters[2].refined)


def test_configure_rejects_unknown_scattering_type():
    _, fitting, _, dataset = make_ni_fit("cmi-fit-scattering")
    dataset.stype = "bad"

    fitting.getServer()
    with pytest.raises(ControlValueError, match="Unknown scattering type"):
        fitting.configure()
