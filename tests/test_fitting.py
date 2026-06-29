#!/usr/bin/env python

"""Tests for the CMI-backed fitting workflow."""

import pytest
from testutils import datafile

from diffpy.pdfgui.control.constraint import Constraint
from diffpy.pdfgui.control.controlerrors import ControlValueError
from diffpy.pdfgui.control.fitting import Fitting
from diffpy.pdfgui.control.pdfguicontrol import PDFGuiControl


class BondAtom(object):
    def __init__(self, element):
        self.element = element


class BondStructure(list):
    def distance(self, i, j):
        return abs(i - j) * 2.5

    def angle(self, i, j, k):
        return 109.5


def make_ni_fit(name="fit"):
    control = PDFGuiControl()
    fitting = control.newFitting(name)
    structure = control.loadStructure(fitting, datafile("Ni.stru"))
    dataset = control.loadDataset(fitting, datafile("Ni_2-8.chi.gr"))
    return control, fitting, structure, dataset


def configure_with_parameter_values(fitting, values):
    fitting.updateParameters()
    for idx, value in values.items():
        fitting.parameters[idx].setInitial(value)
    fitting.getServer()
    fitting.configure()
    fitting.cmirecipe.residual(fitting.cmirecipe.values)


def make_bond_fitting():
    fitting = Fitting("bond-output")
    fitting._configureBondCalculation = lambda struc: None
    return fitting


def test_cmi_variable_output_sorts_and_uses_decimal_format():
    text = "\n".join(
        [
            "Variables (Uncertainties invalid)",
            "------------------------------------------------------------------------------",
            "var1   3.82019748e-01 +/- 8.43526879e-03",
            "var11  8.09749647e+03 +/- 4.35891347e-03",
            "var14  5.31465615e-03 +/- 4.74412805e-04",
            "var17  -2.18977853e-04 +/- 1.02260686e-02",
            "var3   3.52348442e+00 +/- 7.57898514e-04",
            "Residual",
        ]
    )

    sorted_text = Fitting._formatCMIVariables(text)

    var_lines = [line.split()[0] for line in sorted_text.splitlines() if line.startswith("var")]
    assert var_lines == ["var1", "var3", "var11", "var14", "var17"]
    assert "3.82019748e-01" not in sorted_text
    assert "8.09749647e+03" not in sorted_text
    assert "var1   0.38201975 +/- 0.00843527" in sorted_text
    assert "var11  8097.49647000 +/- 0.00435891" in sorted_text


def test_outputBondLengthTypes_uses_legacy_output_format():
    fitting = make_bond_fitting()
    structure = BondStructure([BondAtom("Ni"), BondAtom("Ni")])

    fitting.outputBondLengthTypes(structure, "All", "All", 0, 6)

    lines = fitting.cmiresults.splitlines()
    assert lines[:2] == [
        "=======Calculate Bond Length=========",
        "(All,All) bond lengths in [0A,6A] for current phase :",
    ]
    assert "   Ni (#1)    -   Ni (#1)    =   0 A" in lines
    assert "   Ni (#1)    -   Ni (#2)    =   2.5 A" in lines


def test_outputBondLengthAtoms_uses_legacy_output_format():
    fitting = make_bond_fitting()
    structure = BondStructure([BondAtom("Ni"), BondAtom("Ni")])

    fitting.outputBondLengthAtoms(structure, 1, 2)

    lines = fitting.cmiresults.splitlines()
    assert lines[:2] == [
        "=======Calculate Bond Length=========",
        "Bond length for current phase :",
    ]
    assert lines[2] == "   Ni (#1)    -   Ni (#2)    =   2.5 A"


def test_outputBondAngle_uses_legacy_output_format():
    fitting = make_bond_fitting()
    structure = BondStructure([BondAtom("Ni"), BondAtom("Ni"), BondAtom("Ni")])

    fitting.outputBondAngle(structure, 1, 2, 3)

    lines = fitting.cmiresults.splitlines()
    assert lines[:2] == [
        "=======Calculate Bond Angle=========",
        "Bond angle for current phase :",
    ]
    assert lines[2] == "   Ni (#1)    -   Ni (#2)    -   Ni (#3)    =   109.5 degrees"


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
    assert dataset.Gdiff == dataset.dGcalc
    assert dataset.refined["qdamp"] == pytest.approx(fitting.cmipdfgen.qdamp.value)
    assert dataset.refined["qbroad"] == pytest.approx(fitting.cmipdfgen.qbroad.value)
    assert dataset.refined["dscale"] == pytest.approx(fitting.parameters[2].refined)
    assert structure.refined is not None
    assert structure.refined.lattice.a == pytest.approx(fitting.parameters[1].refined)
    assert "CMI RESULTS" in fitting.cmiresults
    assert "CMI REFINEMENT RESULTS" in fitting.res
    assert "PHASES" in fitting.res
    assert "DATA SETS" in fitting.res
    assert "PARAMETERS" in fitting.res
    assert "=============================== CMI RESULTS" not in fitting.res
    assert "Lattice parameters" in fitting.res
    assert "& angles" in fitting.res
    scale_line = next(line for line in fitting.res.splitlines() if "Scale factor" in line)
    lattice_line = next(line for line in fitting.res.splitlines() if "Lattice parameters" in line)
    angles_line = next(line for line in fitting.res.splitlines() if "& angles" in line)
    assert lattice_line.index(":") == scale_line.index(":")
    assert angles_line.index(":") == scale_line.index(":")
    assert "qmin" in fitting.res
    assert "qmax / qdamp" not in fitting.res
    assert "qbroad / scale" not in fitting.res
    assert "Reduced Chi2" in fitting.res
    assert "Iterations" not in fitting.res
    assert "1:" in fitting.res
    assert "var1    Phase" not in fitting.res
    assert fitting.snapshots


def test_results_summary_reports_pc_relative_phase_content():
    control, fitting, _, dataset = make_ni_fit("cmi-fit-multiphase-results")
    control.loadStructure(fitting, datafile("Ni.stru"), name="Ni second")
    dataset.fitrmax = 5.0
    dataset.pctype = "PC"

    fitting.getServer()
    fitting.configure()
    assert fitting.refine_step() is True

    assert "RELATIVE PHASE CONTENT" in fitting.res
    assert "atoms        unit cells   mass" in fitting.res
    assert "Phase 1  : 0.50000000   0.50000000   0.50000000" in fitting.res
    assert "Phase 2  : 0.50000000   0.50000000   0.50000000" in fitting.res


def test_results_summary_skips_relative_phase_content_for_debye_pdf():
    control, fitting, _, dataset = make_ni_fit("cmi-fit-dpc-results")
    control.loadStructure(fitting, datafile("Ni.stru"), name="Ni second")
    dataset.fitrmax = 5.0
    dataset.pctype = "DPC"

    fitting.getServer()
    fitting.configure()
    assert fitting.refine_step() is True

    assert "Calculator         : DebyePDF" in fitting.res
    assert "RELATIVE PHASE CONTENT" not in fitting.res


def test_refine_step_honors_fixed_parameters():
    _, fitting, structure, _ = make_ni_fit("cmi-fit-fixed")
    structure.constraints["lat(1)"] = Constraint("@1")
    fitting.updateParameters()
    fitting.parameters[1].setInitial(3.7)
    fitting.parameters[1].fixed = True

    fitting.getServer()
    fitting.configure()
    assert fitting.refine_step() is True

    assert fitting.parameters[1].refined == pytest.approx(3.7)
    assert structure.refined.lattice.a == pytest.approx(3.7)


def test_refine_step_supports_dpc_and_neutron_generators():
    _, fitting, _, dataset = make_ni_fit("cmi-fit-dpc-neutron")
    dataset.pctype = "DPC"
    dataset.stype = "N"

    fitting.getServer()
    fitting.configure()
    assert fitting.cmipdfgen.name == "cmipdfgen_0_0"
    assert fitting.refine_step() is True

    assert len(dataset.Gcalc) == len(dataset.crw)
    assert dataset.refined["qdamp"] == pytest.approx(fitting.cmipdfgen.qdamp.value)


def test_refined_dataset_writes_cmi_fit_data():
    _, fitting, _, dataset = make_ni_fit("cmi-fit-writecalc")
    fitting.getServer()
    fitting.configure()
    fitting.refine_step()

    text = dataset.writeCalcStr()

    assert "##### PDFgui fit" in text
    assert "qdamp=" in text
    assert "qbroad=" in text
    assert "dscale=" in text
    data_lines = [line for line in text.splitlines() if line and line[0].isdigit()]
    assert len(data_lines) == len(dataset.rcalc)


def test_structure_constraints_map_to_all_cmi_phase_generators():
    control, fitting, structure, _ = make_ni_fit("cmi-fit-structure-map")
    control.loadDataset(fitting, datafile("Ni_2-8.chi.gr"), name="second-dataset")
    constraints = {
        "pscale": 1,
        "lat(1)": 2,
        "delta1": 3,
        "delta2": 4,
        "sratio": 5,
        "x(1)": 6,
        "y(1)": 7,
        "z(1)": 8,
        "u11(1)": 9,
        "u22(1)": 10,
        "u33(1)": 11,
        "u12(1)": 12,
        "u13(1)": 13,
        "u23(1)": 14,
        "occ(1)": 15,
    }
    structure.setvar("rcut", 4.0)
    for name, idx in constraints.items():
        structure.constraints[name] = Constraint("@%i" % idx)
    configure_with_parameter_values(
        fitting,
        {
            1: 0.4,
            2: 3.6,
            3: 0.1,
            4: 0.2,
            5: 1.5,
            6: 0.11,
            7: 0.12,
            8: 0.13,
            9: 0.01,
            10: 0.02,
            11: 0.03,
            12: 0.004,
            13: 0.005,
            14: 0.006,
            15: 0.9,
        },
    )

    for context in fitting._cmicontexts:
        generator_context = context["generators"][0]
        generator = generator_context["generator"]
        lattice = generator.phase.getLattice()
        atom = generator.phase.getScatterers()[0]
        assert generator_context["phase_scale"].value == pytest.approx(0.4)
        assert lattice.a.value == pytest.approx(3.6)
        assert generator.delta1.value == pytest.approx(0.1)
        assert generator.delta2.value == pytest.approx(0.2)
        assert generator.sratio.value == pytest.approx(1.5)
        assert atom.x.value == pytest.approx(0.11)
        assert atom.y.value == pytest.approx(0.12)
        assert atom.z.value == pytest.approx(0.13)
        assert atom.U11.value == pytest.approx(0.01)
        assert atom.U22.value == pytest.approx(0.02)
        assert atom.U33.value == pytest.approx(0.03)
        assert atom.U12.value == pytest.approx(0.004)
        assert atom.U13.value == pytest.approx(0.005)
        assert atom.U23.value == pytest.approx(0.006)
        assert atom.occupancy.value == pytest.approx(0.9)


def test_dataset_constraints_map_to_all_cmi_generators_for_dataset():
    control, fitting, _, first_dataset = make_ni_fit("cmi-fit-dataset-map")
    control.loadStructure(fitting, datafile("Ni.stru"), name="second-structure")
    second_dataset = control.loadDataset(fitting, datafile("Ni_2-8.chi.gr"), name="second-dataset")
    first_dataset.constraints["qdamp"] = Constraint("@1")
    first_dataset.constraints["qbroad"] = Constraint("@2")
    first_dataset.constraints["dscale"] = Constraint("@3")
    second_dataset.qdamp = 0.03
    second_dataset.qbroad = 0.04

    configure_with_parameter_values(fitting, {1: 0.011, 2: 0.022, 3: 0.333})

    first_context, second_context = fitting._cmicontexts
    assert first_context["contribution"].scale.value == pytest.approx(0.333)
    for generator_context in first_context["generators"]:
        generator = generator_context["generator"]
        assert generator.qdamp.value == pytest.approx(0.011)
        assert generator.qbroad.value == pytest.approx(0.022)
    for generator_context in second_context["generators"]:
        generator = generator_context["generator"]
        assert generator.qdamp.value == pytest.approx(0.03)
        assert generator.qbroad.value == pytest.approx(0.04)


def test_phase_options_initialize_cmi_fit_generators():
    _, fitting, structure, _ = make_ni_fit("cmi-fit-phase-options")
    structure.setvar("delta1", 0.2)
    structure.setvar("delta2", 0.3)
    structure.setvar("sratio", 1.7)
    structure.setvar("rcut", 4.0)
    structure.setvar("spdiameter", 15.0)
    structure.setvar("stepcut", 0.7)

    fitting.getServer()
    fitting.configure()

    generator = fitting._cmicontexts[0]["generators"][0]["generator"]
    assert generator.delta1.value == pytest.approx(0.2)
    assert generator.delta2.value == pytest.approx(0.3)
    assert generator.sratio.value == pytest.approx(1.7)
    assert generator._calc.spdiameter == pytest.approx(15.0)
    assert generator._calc.stepcut == pytest.approx(0.7)


def test_sratio_constraint_updates_refined_structure():
    _, fitting, structure, _ = make_ni_fit("cmi-fit-sratio")
    structure.setvar("rcut", 4.0)
    structure.constraints["sratio"] = Constraint("@1")
    fitting.updateParameters()
    fitting.parameters[1].setInitial(1.5)

    fitting.getServer()
    fitting.configure()
    generator = fitting._cmicontexts[0]["generators"][0]["generator"]
    assert generator.sratio.value == pytest.approx(1.5)
    assert fitting.refine_step() is True

    assert structure.refined.getvar("sratio") == pytest.approx(fitting.parameters[1].refined)


def test_pair_selection_changes_cmi_fit_generator_result():
    _, all_fit, _, all_dataset = make_ni_fit("cmi-fit-all-pairs")
    all_fit.getServer()
    all_fit.configure()
    all_fit.refine_step()

    _, pair_fit, pair_structure, pair_dataset = make_ni_fit("cmi-fit-index-pair")
    pair_structure.setSelectedPairs("1-1")
    pair_fit.getServer()
    pair_fit.configure()
    pair_fit.refine_step()

    assert len(pair_dataset.Gcalc) == len(all_dataset.Gcalc)
    assert pair_dataset.Gcalc != all_dataset.Gcalc


def test_molecular_mode_builds_three_cmi_generators():
    _, fitting, structure, dataset = make_ni_fit("cmi-fit-molecular")
    structure.setMolecularMode(True)
    structure.setMoleculeAtoms("1:2")
    structure.setvar("uintra", 0.002)
    structure.setvar("uinter", 0.02)
    dataset.pctype = "DPC"
    dataset.fitrmax = 5.0

    fitting.getServer()
    fitting.configure()

    generator_contexts = fitting._cmicontexts[0]["generators"]
    assert [context["molecular_role"] for context in generator_contexts] == ["gm", "gc", "gmp"]
    assert [context["generator"].__class__.__name__ for context in generator_contexts] == [
        "DebyePDFGenerator",
        "PDFGenerator",
        "DebyePDFGenerator",
    ]
    assert [context["atom_map"] for context in generator_contexts] == [[0, 1], [0, 1, 2, 3], [0, 1]]
    assert fitting.refine_step() is True
    assert len(dataset.Gcalc) == len(dataset.crw)


def test_molecular_u_constraints_map_to_cmi_generators():
    _, fitting, structure, _ = make_ni_fit("cmi-fit-molecular-u")
    structure.setMolecularMode(True)
    structure.setMoleculeAtoms("1:2")
    structure.constraints["uintra"] = Constraint("@1")
    structure.constraints["uinter"] = Constraint("@2")

    configure_with_parameter_values(fitting, {1: 0.003, 2: 0.03})

    by_role = {context["molecular_role"]: context["generator"] for context in fitting._cmicontexts[0]["generators"]}
    gm_atoms = by_role["gm"].phase.getScatterers()
    gc_atoms = by_role["gc"].phase.getScatterers()
    gmp_atoms = by_role["gmp"].phase.getScatterers()
    assert all(atom.U11.value == pytest.approx(0.003) for atom in gm_atoms)
    assert all(atom.U22.value == pytest.approx(0.003) for atom in gm_atoms)
    assert all(atom.U33.value == pytest.approx(0.003) for atom in gm_atoms)
    assert all(atom.U11.value == pytest.approx(0.03) for atom in gc_atoms[:2])
    assert all(atom.U22.value == pytest.approx(0.03) for atom in gc_atoms[:2])
    assert all(atom.U33.value == pytest.approx(0.03) for atom in gc_atoms[:2])
    assert all(atom.U11.value == pytest.approx(structure[idx + 2].U[0, 0]) for idx, atom in enumerate(gc_atoms[2:]))
    assert all(atom.U22.value == pytest.approx(structure[idx + 2].U[1, 1]) for idx, atom in enumerate(gc_atoms[2:]))
    assert all(atom.U33.value == pytest.approx(structure[idx + 2].U[2, 2]) for idx, atom in enumerate(gc_atoms[2:]))
    assert all(atom.U11.value == pytest.approx(0.03) for atom in gmp_atoms)


def test_molecular_row_u_constraints_map_only_selected_atoms():
    _, fitting, structure, _ = make_ni_fit("cmi-fit-molecular-row-u")
    structure.setMolecularMode(True)
    structure.setMoleculeAtoms("1:2")
    structure.constraints["uintra(1)"] = Constraint("@1")
    structure.constraints["uinter(2)"] = Constraint("@2")

    configure_with_parameter_values(fitting, {1: 0.007, 2: 0.04})

    by_role = {context["molecular_role"]: context["generator"] for context in fitting._cmicontexts[0]["generators"]}
    gm_atoms = by_role["gm"].phase.getScatterers()
    gc_atoms = by_role["gc"].phase.getScatterers()
    gmp_atoms = by_role["gmp"].phase.getScatterers()
    assert gm_atoms[0].U11.value == pytest.approx(0.007)
    assert gm_atoms[1].U11.value == pytest.approx(structure.getvar("uintra"))
    assert gc_atoms[0].U11.value == pytest.approx(structure.getvar("uinter"))
    assert gc_atoms[1].U11.value == pytest.approx(0.04)
    assert gmp_atoms[0].U11.value == pytest.approx(structure.getvar("uinter"))
    assert gmp_atoms[1].U11.value == pytest.approx(0.04)


def test_molecular_mode_skips_selected_atom_adp_constraints():
    _, fitting, structure, _ = make_ni_fit("cmi-fit-molecular-adp-skip")
    structure.setMolecularMode(True)
    structure.setMoleculeAtoms("1:2")
    structure.constraints["u11(1)"] = Constraint("@1")
    structure.constraints["u11(3)"] = Constraint("@2")
    structure.constraints["u12(2)"] = Constraint("@3")
    structure.constraints["uintra"] = Constraint("@4")
    structure.constraints["uinter"] = Constraint("@5")

    configure_with_parameter_values(fitting, {1: 0.011, 2: 0.022, 3: 0.033, 4: 0.004, 5: 0.04})

    by_role = {context["molecular_role"]: context["generator"] for context in fitting._cmicontexts[0]["generators"]}
    gm_atoms = by_role["gm"].phase.getScatterers()
    gc_atoms = by_role["gc"].phase.getScatterers()
    gmp_atoms = by_role["gmp"].phase.getScatterers()
    assert gm_atoms[0].U11.value == pytest.approx(0.004)
    assert gm_atoms[1].U12.value == pytest.approx(0.0)
    assert gc_atoms[0].U11.value == pytest.approx(0.04)
    assert gc_atoms[1].U12.value == pytest.approx(0.0)
    assert gc_atoms[2].U11.value == pytest.approx(0.022)
    assert gmp_atoms[0].U11.value == pytest.approx(0.04)


def test_molecular_results_summary_reports_settings():
    _, fitting, structure, dataset = make_ni_fit("cmi-fit-molecular-summary")
    structure.setMolecularMode(True)
    structure.setMoleculeAtoms("1:2")
    structure.setvar("uintra", 0.002)
    structure.setvar("uinter", 0.02)
    dataset.fitrmax = 5.0

    fitting.getServer()
    fitting.configure()
    assert fitting.refine_step() is True

    assert "Molecular PDF      : enabled" in fitting.res
    assert "Molecule atoms     : 1:2" in fitting.res
    assert "Uintra / Uinter    : 0.00200000 / 0.02000000" in fitting.res


def test_cmi_refinement_results_survive_project_save_load(tmp_path):
    control, fitting, structure, dataset = make_ni_fit("cmi-fit-save-load")
    structure.constraints["lat(1)"] = Constraint("@1")
    fitting.getServer()
    fitting.configure()
    fitting.refine_step()
    project_path = tmp_path / "cmi-results.ddp"

    control.save(str(project_path))
    loaded_control = PDFGuiControl()
    loaded_control.load(str(project_path))

    loaded_fit = loaded_control.fits[-1]
    loaded_structure = loaded_fit.strucs[0]
    loaded_dataset = loaded_fit.datasets[0]
    assert loaded_fit.name == fitting.name
    assert loaded_fit.rw == pytest.approx(fitting.rw)
    assert len(loaded_fit.snapshots) == 1
    assert loaded_dataset.refined["qdamp"] == pytest.approx(dataset.refined["qdamp"])
    assert loaded_dataset.refined["qbroad"] == pytest.approx(dataset.refined["qbroad"])
    assert loaded_dataset.refined["dscale"] == pytest.approx(dataset.refined["dscale"])
    assert len(loaded_dataset.Gcalc) == len(dataset.Gcalc)
    assert loaded_structure.refined.lattice.a == pytest.approx(structure.refined.lattice.a)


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


def test_multi_dataset_rw_uses_all_dataset_residuals():
    control, fitting, _, first_dataset = make_ni_fit("cmi-fit-multi-rw")
    second_dataset = control.loadDataset(fitting, datafile("Ni_2-8.chi.gr"), name="second-dataset")
    second_dataset.dscale = 0.5

    fitting.getServer()
    fitting.configure()
    fitting.refine_step()

    residual = 0.0
    normalizer = 0.0
    for dataset in (first_dataset, second_dataset):
        residual += sum(value * value for value in dataset.dGcalc)
        normalizer += sum(value * value for value in dataset.Gtrunc)
    assert fitting.rw == pytest.approx((residual / normalizer) ** 0.5)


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


def test_snapshot_getdata_returns_cmi_refinement_values():
    _, fitting, structure, dataset = make_ni_fit("cmi-fit-snapshots")
    structure.constraints["lat(1)"] = Constraint("@1")
    dataset.constraints["dscale"] = Constraint("@2")

    fitting.getServer()
    fitting.configure()
    fitting.refine_step()

    assert dataset.getData("Gcalc") == dataset.Gcalc
    assert dataset.getData("crw") == dataset.crw
    assert dataset.getData("dscale") == pytest.approx(dataset.refined["dscale"])
    assert structure.getData("lat(1)") == pytest.approx(structure.refined.lattice.a)
    assert fitting.getData("rw") == pytest.approx(fitting.rw)
    assert fitting.getData(1) == pytest.approx(fitting.parameters[1].refined)


def test_configure_rejects_unknown_scattering_type():
    _, fitting, _, dataset = make_ni_fit("cmi-fit-scattering")
    dataset.stype = "bad"

    fitting.getServer()
    with pytest.raises(ControlValueError, match="Unknown scattering type"):
        fitting.configure()
