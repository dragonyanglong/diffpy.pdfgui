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


def test_configure_rejects_unsupported_multi_dataset_phase_until_mapped():
    control, fitting, _, _ = make_ni_fit("cmi-fit-single-scope")
    control.loadDataset(fitting, datafile("Ni_2-8.chi.gr"), name="second-dataset")

    fitting.getServer()
    with pytest.raises(ControlValueError, match="one dataset and one structure"):
        fitting.configure()


def test_configure_rejects_unknown_scattering_type():
    _, fitting, _, dataset = make_ni_fit("cmi-fit-scattering")
    dataset.stype = "bad"

    fitting.getServer()
    with pytest.raises(ControlValueError, match="Unknown scattering type"):
        fitting.configure()
