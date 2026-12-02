"""Headless mPDF checks using MnO fixtures from PDFgui and diffpy.mpdf."""

from pathlib import Path

import numpy as np
import pytest

from diffpy.pdfgui.control.constraint import Constraint
from diffpy.pdfgui.control.controlerrors import ControlValueError
from diffpy.pdfgui.control.magneticpdf import DEFAULT_ORDERED_MOMENTS
from diffpy.pdfgui.control.pdfguicontrol import PDFGuiControl
from diffpy.structure import loadStructure

mpdf = pytest.importorskip("diffpy.mpdf")

DATA = Path(__file__).resolve().parent / "testdata" / "mpdf"


def _mno_phase(filename="1.31_MnO.mcif"):
    control = PDFGuiControl()
    fit = control.newFitting("MnO magnetic PDF")
    fit.setMagneticMode(True)
    phase = control.loadStructure(fit, str(DATA / filename))
    manganese = {
        index for index, atom in enumerate(phase, start=1) if atom.element in ("Mn", "Mn2+")
    }
    if filename == "MnO_cubic.cif":
        for index in manganese:
            phase.setMagneticAtom(index, True)
    assert phase.magnetic_atoms == manganese
    assert all(phase.getMagneticIon(index) == "Mn2+" for index in manganese)
    return control, fit, phase


def _configure_cubic_afm(phase):
    for key in ("kx", "ky", "kz"):
        phase.setvar(key, 0.5)
    phase.setvar("theta", 90.0)
    phase.setvar("phi", -45.0)


def test_mcif_import_sets_magnetic_phase_and_neutron_defaults(tmp_path):
    control, fit, phase = _mno_phase()
    assert (phase.lattice.a, phase.lattice.b, phase.lattice.c) == pytest.approx((8.892,) * 3)
    lattice = phase.getAtomicLattice()
    assert (lattice.a, lattice.b, lattice.c) == pytest.approx((4.446,) * 3)
    parent_k = tuple(phase.getvar(key) for key in ("kx", "ky", "kz"))
    assert parent_k == (0.5, 0.5, 0.5)
    assert phase.magneticKVectorToModel(parent_k) == (0.0, 0.0, 0.0)
    phase.setvar("kx", 0.55)
    assert phase.getvar("kx") == pytest.approx(0.55)
    assert phase.magneticKVectorToModel((0.55, 0.5, 0.5)) == pytest.approx((0.1, 0.0, 0.0))
    phase.setvar("kx", "")
    assert phase.getvar("kx") == 0.5
    assert phase.getvar("theta") == pytest.approx(np.degrees(np.arccos(-2 / np.sqrt(6))))
    assert phase.getvar("phi") == pytest.approx(45.0)
    assert control.newCalculation(fit, "Simulation").stype == "N"

    data = tmp_path / "without_scatterer.gr"
    data.write_text("0.1 1.0\n0.2 2.0\n0.3 3.0\n")
    assert control.loadDataset(fit, str(data)).stype == "N"
    atomic_fit = control.newFitting("Atomic PDF")
    assert control.newCalculation(atomic_fit, "Simulation").stype == "X"
    assert control.loadDataset(atomic_fit, str(data)).stype == "X"


def test_project_retains_mcif_parent_cell(tmp_path):
    control, _, initial = _mno_phase()
    initial.setvar("umagiso", 0.025)
    project = str(tmp_path / "MnO.ddp")
    control.save(project)

    reopened = PDFGuiControl()
    reopened.load(project)
    phase = reopened.fits[0].strucs[0]
    assert phase.getAtomicLattice().a == pytest.approx(4.446)
    assert tuple(phase.getvar(key) for key in ("kx", "ky", "kz")) == (0.5, 0.5, 0.5)
    assert phase.getvar("umagiso") == 0.025


def test_upstream_cubic_mno_reference():
    """Reproduce diffpy.mpdf's cubic MnO test with the copied CIF."""
    crystal = loadStructure(str(DATA / "MnO_cubic.cif"))
    species = mpdf.MagSpecies(
        struc=crystal,
        strucIdxs=[i for i, atom in enumerate(crystal) if atom.element in ("Mn", "Mn2+")],
        basisvecs=np.array([[1, -1, 0]]),
        kvecs=np.array([[0.5, 0.5, 0.5]]),
        ffparamkey="Mn2",
    )
    structure = mpdf.MagStructure()
    structure.loadSpecies(species)
    structure.makeAll()
    r, curve = mpdf.MPDFcalculator(magstruc=structure).calc(normalized=False)

    assert r[100] == pytest.approx(1.0)
    assert curve[100] == pytest.approx(20.7848, abs=5e-4)


def test_pdfgui_magnetic_calculation_applies_phase_scales():
    control, fit, phase = _mno_phase()
    calc = control.newCalculation(fit, "MnO simulation")
    calc.setRGrid(0.3, 0.04, 8.0)
    # Even a saved Normalized setting must use D(r) while the choice is hidden.
    calc.mpdf_normalized = True
    phase.setvar("ordscale", 2.0)
    phase.setvar("parascale", 0.0)
    calc.calculate()
    r = np.asarray(calc.rcalc)
    ordered = np.asarray(calc.Gcalc)

    phase.setvar("parascale", 3.0)
    calc.calculate()
    with_para = np.asarray(calc.Gcalc)
    phase.setvar("ordscale", 4.0)
    phase.setvar("pscale", 0.5)
    calc.calculate()

    assert len(r) > 100
    assert np.isfinite(with_para).all()
    assert np.max(np.abs((with_para - ordered)[r < 1.0])) > 0.1
    np.testing.assert_allclose(calc.Gcalc, (with_para + ordered) / 2)


@pytest.mark.parametrize("filename", ["1.31_MnO.mcif", "MnO_cubic.cif"])
def test_pdfgui_calculates_and_refines_phase_umagiso(filename, tmp_path):
    control, fit, phase = _mno_phase(filename)
    if filename.endswith(".cif"):
        _configure_cubic_afm(phase)
    assert phase.getvar("umagiso") == 0.01
    for invalid in (0, -0.01, np.nan, np.inf):
        with pytest.raises(ControlValueError, match="umagiso"):
            phase.setvar("umagiso", invalid)
    assert phase.getvar("umagiso") == 0.01

    calc = control.newCalculation(fit, "MnO peak width")
    calc.setRGrid(0.5, 0.03125, 8.5)
    calc.calculate()
    default_curve = np.asarray(calc.Gcalc)
    target = 0.045
    phase.setvar("umagiso", target)
    calc.calculate()
    assert np.isfinite(calc.Gcalc).all()
    assert not np.allclose(calc.Gcalc, default_curve)

    dataset = _synthetic_magnetic_dataset(control, fit, calc, tmp_path / "peak_width.gr")
    phase.setvar("umagiso", 0.01)
    phase.constraints["umagiso"] = Constraint("@1")
    fit.getServer()
    fit.configure()
    assert fit.refine_step()
    assert fit.rw < 0.01
    assert phase.refined.getvar("umagiso") == pytest.approx(target, abs=1e-4)
    np.testing.assert_allclose(dataset.Gcalc, dataset.Gtrunc, atol=0.01, rtol=1e-4)

    path = str(tmp_path / "peak_width.ddp")
    control.save(path)
    reopened = PDFGuiControl()
    reopened.load(path)
    restored = reopened.fits[0].strucs[0]
    assert restored.getvar("umagiso") == 0.01
    assert restored.constraints["umagiso"].formula == "@1"
    assert restored.refined.getvar("umagiso") == pytest.approx(target, abs=1e-4)


@pytest.mark.parametrize("rstep", [0.01, np.pi / 35])
def test_pdfgui_calculates_mpdf_from_cubic_cif(rstep):
    control, fit, phase = _mno_phase("MnO_cubic.cif")
    calc = control.newCalculation(fit, "Cubic MnO simulation")
    calc.setRGrid(0.1, rstep, 10.0)
    assert phase.magnetic_atoms == {1, 2, 3, 4}
    calc.calculate()
    zero_k = np.asarray(calc.Gcalc)

    _configure_cubic_afm(phase)
    calc.calculate()
    assert len(calc.rcalc) == calc.rlen
    np.testing.assert_allclose(np.diff(calc.rcalc), rstep)
    assert np.isfinite(calc.Gcalc).all()
    assert not np.allclose(calc.Gcalc, zero_k)


def test_mno_cif_and_mcif_agree_with_the_same_phase_scales():
    """Compare the two descriptions of the same MnO order on the same grid."""
    curves = []
    for filename in ("1.31_MnO.mcif", "MnO_cubic.cif"):
        control, fit, phase = _mno_phase(filename)
        if filename == "MnO_cubic.cif":
            _configure_cubic_afm(phase)
        phase.setvar("ordscale", 20.0)
        phase.setvar("parascale", 20.0)
        phase.setvar("theta", 90)
        phase.setvar("phi", 0)
        calc = control.newCalculation(fit, "Equivalent MnO models")
        calc.setRGrid(0.1, 0.01, 10.0)
        calc.calculate()
        curves.append(np.asarray(calc.Gcalc))

    np.testing.assert_allclose(curves[0], curves[1], atol=1e-7, rtol=1e-7)


def test_site_moment_defaults_are_per_element():
    _, _, cubic = _mno_phase("MnO_cubic.cif")
    initial = cubic.getMagneticMoment(1)
    assert initial == pytest.approx((5.658321306, 0.0, 0.0))
    cubic.setMagneticIon(1, "Mn3+")
    assert cubic.getMagneticMoment(1) == initial
    assert len(DEFAULT_ORDERED_MOMENTS) == 33
    _, _, mcif = _mno_phase()
    assert mcif.getMagneticMoment(1) == pytest.approx((2.31, 2.31, -4.62))


def test_magnetic_site_and_ion_change_simulated_curve(tmp_path):
    control, fit, phase = _mno_phase("MnO_cubic.cif")
    _configure_cubic_afm(phase)
    calc = control.newCalculation(fit, "Magnetic sites and form factors")
    calc.setRGrid(0.5, 0.03125, 8.5)
    calc.calculate()
    all_sites = np.asarray(calc.Gcalc)

    phase.setMagneticAtom(2, False)
    calc.calculate()
    fewer_sites = np.asarray(calc.Gcalc)
    assert not np.allclose(all_sites, fewer_sites)

    moment = phase.getMagneticMoment(1)
    phase.setMagneticIon(1, "Mn3+")
    calc.calculate()
    assert phase.getMagneticMoment(1) == moment
    assert not np.allclose(fewer_sites, calc.Gcalc)
    _assert_magnetic_fit_with_fixed_settings(control, fit, calc, tmp_path / "sites.gr")


def _synthetic_magnetic_dataset(control, fit, calc, path, *, scale=1.0):
    """Use the simulation curve as data with the same instrument settings."""
    np.savetxt(path, np.column_stack((calc.rcalc, scale * np.asarray(calc.Gcalc))))
    dataset = control.loadDataset(fit, str(path))
    dataset.qmin, dataset.qmax, dataset.qdamp = calc.qmin, calc.qmax, calc.qdamp
    dataset.fitrmin, dataset.fitrmax = calc.rcalc[0], calc.rcalc[-1]
    dataset.setFitSamplingType("custom", calc.rstep)
    return dataset


def _assert_magnetic_fit_with_fixed_settings(control, fit, calc, path):
    # Refine only the data scale to verify that the fit uses the fixed inputs.
    dataset = _synthetic_magnetic_dataset(control, fit, calc, path, scale=1.3)
    dataset.constraints["dscale"] = Constraint("@1")
    fit.getServer()
    fit.configure()
    assert fit.refine_step()
    assert dataset.refined["dscale"] == pytest.approx(1.3, abs=1e-3)
    assert fit.rw < 0.01


def test_magnetic_refines_phase_width_and_both_scales_together(tmp_path):
    control, fit, phase = _mno_phase()
    target = {"ordscale": 0.12, "parascale": 2.5, "umagiso": 0.018}
    for key, value in target.items():
        phase.setvar(key, value)
    calc = control.newCalculation(fit, "Magnetic peak width and scales")
    calc.setRGrid(0.5, 0.03125, 8.5)
    calc.calculate()
    _synthetic_magnetic_dataset(control, fit, calc, tmp_path / "width_and_scales.gr")
    for index, (key, value) in enumerate(
        (("ordscale", 0.1), ("parascale", 2.0), ("umagiso", 0.04)), start=1
    ):
        phase.setvar(key, value)
        phase.constraints[key] = Constraint(f"@{index}")
    fit.getServer()
    fit.configure()
    assert fit.refine_step()
    assert fit.rw < 0.01
    assert {key: phase.refined.getvar(key) for key in target} == pytest.approx(target, rel=1e-3)


@pytest.mark.parametrize(
    ("key", "initial", "target", "fixed", "tolerance"),
    [
        ("ordscale", 0.1, 0.15, {}, 1e-4),
        ("parascale", 2.0, 3.0, {}, 1e-3),
        ("pscale", 1.0, 1.25, {}, 1e-4),
        ("theta", 64.0, 73.0, {}, 0.05),
        ("phi", 19.0, 25.0, {}, 0.05),
        ("xi", 12.0, 7.0, {}, 0.02),
        ("kx", 0.45, 0.42, {"ky": 0.44, "kz": 0.53}, 1e-4),
        ("ky", 0.42, 0.39, {"kx": 0.46, "kz": 0.53}, 1e-4),
        ("kz", 0.53, 0.56, {"kx": 0.46, "ky": 0.44}, 1e-4),
        ("my(1)", 1.0, 1.6, {"mz(1)": 0.8}, 0.01),
        ("mz(1)", 1.6, 2.2, {"my(1)": 1.2}, 0.01),
        ("lat(1)", 4.446, 4.53, {}, 0.015),
        ("lat(2)", 4.446, 4.53, {}, 0.015),
        ("lat(3)", 4.446, 4.53, {}, 0.015),
        ("lat(4)", 93.0, 96.0, {}, 0.5),
        ("lat(5)", 93.0, 96.0, {}, 0.5),
        ("lat(6)", 93.0, 96.0, {}, 0.5),
    ],
)
def test_magnetic_parameter_changes_simulation_and_can_be_refined(
    key, initial, target, fixed, tolerance, tmp_path
):
    control, fit, phase = _mno_phase("MnO_cubic.cif")
    _configure_cubic_afm(phase)
    settings = {"ordscale": 0.1, "parascale": 2, "theta": 70, "phi": 25, **fixed}
    for name, value in settings.items():
        phase.setvar(name, value)
    calc = control.newCalculation(fit, "Synthetic single parameter reference")
    # Align the endpoints and step on the calculator's internal grid.
    # Lattice changes move pair distances between bins, so use a finer grid.
    rstep = 0.0078125 if key.startswith("lat(") else 0.03125
    calc.setRGrid(0.5, rstep, 8.5)
    calc.qdamp = calc.qmax = 0.0
    phase.setvar(key, initial)
    calc.calculate()
    initial_curve = np.asarray(calc.Gcalc)
    phase.setvar(key, target)
    calc.calculate()
    assert not np.allclose(initial_curve, calc.Gcalc)

    dataset = _synthetic_magnetic_dataset(control, fit, calc, tmp_path / "reference.gr")
    phase.setvar(key, initial)
    phase.constraints[key] = Constraint("@1")
    fit.getServer()
    fit.configure()
    initial_rw = np.linalg.norm(fit.cmirecipe.residual(fit.cmirecipe.values)) / np.linalg.norm(
        dataset.Gtrunc
    )
    assert fit.refine_step()
    assert fit.rw < initial_rw
    assert phase.refined.getvar(key) == pytest.approx(target, abs=tolerance)


@pytest.mark.parametrize(
    ("attribute", "initial", "target"),
    [("qdamp", 0.0, 0.12), ("qmin", 0.0, 2.5), ("qmax", 18.0, 28.0)],
)
def test_magnetic_instrument_settings_reach_calculation_and_fit(
    attribute, initial, target, tmp_path
):
    control, fit, _ = _mno_phase()
    calc = control.newCalculation(fit, "Instrument settings")
    calc.setRGrid(0.5, 0.03125, 8.5)
    calc.qmax = 25.0
    setattr(calc, attribute, initial)
    calc.calculate()
    initial_curve = np.asarray(calc.Gcalc)
    setattr(calc, attribute, target)
    calc.calculate()
    assert not np.allclose(initial_curve, calc.Gcalc)

    _assert_magnetic_fit_with_fixed_settings(control, fit, calc, tmp_path / "instrument.gr")


@pytest.mark.parametrize("filename", ["1.31_MnO.mcif", "MnO_cubic.cif"])
def test_pdfgui_refines_and_saves_site_moment(filename, tmp_path):
    control, fit, phase = _mno_phase(filename)
    if filename == "MnO_cubic.cif":
        _configure_cubic_afm(phase)
    phase.setvar("ordscale", 1.0)
    phase.setvar("my(1)", 1.2)
    phase.setvar("mz(1)", 0.8)
    start = phase.getvar("mx(1)")
    expected = start + 1.5
    calc = control.newCalculation(fit, "Site moment reference")
    calc.setRGrid(0.1, 0.04, 8.0)
    calc.qdamp = calc.qmax = 0.0
    calc.calculate()
    initial_curve = np.asarray(calc.Gcalc)
    phase.setvar("mx(1)", expected)
    calc.calculate()
    assert not np.allclose(initial_curve, calc.Gcalc)

    observed = tmp_path / "moments.gr"
    np.savetxt(observed, np.column_stack((calc.rcalc, calc.Gcalc)))
    dataset = control.loadDataset(fit, str(observed))
    dataset.qdamp = dataset.qmax = 0.0
    phase.setvar("mx(1)", start)
    phase.constraints["mx(1)"] = Constraint("@1")
    fit.getServer()
    fit.configure()
    assert fit.refine_step()
    assert fit.rw < 0.01
    assert phase.refined.getMagneticMoment(1) == pytest.approx((expected, 1.2, 0.8), abs=0.01)

    path = str(tmp_path / "moments.ddp")
    control.save(path)
    reopened = PDFGuiControl()
    reopened.load(path)
    restored = reopened.fits[0].strucs[0]
    assert restored.getMagneticMoment(1) == pytest.approx((start, 1.2, 0.8))
    assert restored.getMagneticMoment(1, restored.refined.magnetic_moments) == pytest.approx(
        (expected, 1.2, 0.8), abs=0.01
    )


def _fit_mno(filename="1.31_MnO.mcif", sampling="custom", fit_range=(0.3, 15.0)):
    control, fit, phase = _mno_phase(filename)
    dataset = control.loadDataset(fit, str(DATA / "testdata.gr"))
    dataset.dscale = 1.0
    dataset.fitrmin, dataset.fitrmax = fit_range
    dataset.setFitSamplingType(sampling, 0.03)
    dataset.mpdf_normalized = True  # Legacy projects still fit unnormalized D(r).
    if filename == "MnO_cubic.cif":
        _configure_cubic_afm(phase)
    phase.setvar("ordscale", 0.1)
    phase.setvar("parascale", 2.0)
    phase.constraints["ordscale"] = Constraint("@1")
    phase.constraints["parascale"] = Constraint("@2")
    fit.getServer()
    fit.configure()
    initial_residual = np.linalg.norm(fit.cmirecipe.residual(fit.cmirecipe.values))
    assert fit.refine_step()
    initial_rw = initial_residual / np.linalg.norm(dataset.Gtrunc)
    return fit, phase, dataset, initial_rw


@pytest.mark.parametrize("filename", ["1.31_MnO.mcif", "MnO_cubic.cif"])
def test_pdfgui_refines_mno_magnetic_pdf(filename):
    fit, phase, dataset, initial_rw = _fit_mno(filename)

    assert len(dataset.rcalc) > 400
    assert np.isfinite(dataset.Gcalc).all()
    assert fit.rw == pytest.approx(dataset.crw[-1])
    assert fit.rw < 0.60
    assert fit.rw < initial_rw
    assert phase.refined.getvar("ordscale") > 0
    assert phase.refined.getvar("parascale") > 0


@pytest.mark.parametrize("sampling", ["data", "Nyquist"])
def test_pdfgui_fits_mpdf_on_standard_sampling_grids(sampling):
    # These steps can give diffpy.mpdf an odd convolution kernel length.
    fit, _, dataset, initial_rw = _fit_mno(sampling=sampling, fit_range=(0.5, 20.0))
    r = np.asarray(dataset.rcalc)
    assert np.isfinite(dataset.Gcalc).all()
    assert len(r) == len(dataset.Gcalc) == len(dataset.Gtrunc)
    # PDFgui serializes the resampled profile with six significant digits.
    np.testing.assert_allclose(np.diff(r), dataset.fitrstep, atol=1e-4)
    assert fit.rw < initial_rw
    if sampling == "data":
        assert (r[0], r[-1]) == pytest.approx((0.5, 20.0))
        assert len(r) == 1951


@pytest.mark.parametrize("filename", ["1.31_MnO.mcif", "MnO_cubic.cif"])
def test_pdfgui_refines_magnetic_parent_lattice(filename, tmp_path):
    control, fit, phase = _mno_phase(filename)
    if filename == "MnO_cubic.cif":
        _configure_cubic_afm(phase)
    phase.setvar("ordscale", 0.1)
    phase.setvar("parascale", 2.0)
    calc = control.newCalculation(fit, "Lattice reference")
    calc.setRGrid(1.0, 0.01, 10.0)
    calc.qdamp = calc.qmax = 0.0
    calc.calculate()
    initial_curve = np.asarray(calc.Gcalc)

    lattice_keys = tuple(f"lat({i})" for i in range(1, 7))
    for key in lattice_keys[:3]:
        phase.setvar(key, 4.52)
    calc.calculate()
    assert not np.allclose(calc.Gcalc, initial_curve)

    observed = tmp_path / "lattice.gr"
    np.savetxt(observed, np.column_stack((calc.rcalc, calc.Gcalc)))
    dataset = control.loadDataset(fit, str(observed))
    dataset.qdamp = dataset.qmax = 0.0
    dataset.fitrmin, dataset.fitrmax = 1.1, 9.9
    for key in lattice_keys[:3]:
        phase.setvar(key, 4.446)
        phase.constraints[key] = Constraint("@1")
    for key in lattice_keys[3:]:
        phase.constraints[key] = Constraint("@2")

    fit.updateParameters()
    fit.parameters[2].fixed = True
    fit.getServer()
    fit.configure()
    assert fit.parameters[1].initialValue() == pytest.approx(4.446)
    assert fit.refine_step()
    assert fit.rw < 0.10
    assert phase.refined.getAtomicLattice().abcABG() == pytest.approx(
        (4.52, 4.52, 4.52, 90, 90, 90), abs=0.01
    )


def save_fit_plot(path):
    """Run the same fit as the regression test and save the observed and fitted curves."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fit, phase, dataset, initial_rw = _fit_mno()
    figure = Figure(figsize=(8.4, 5.2), layout="constrained")
    FigureCanvasAgg(figure)
    main, residual = figure.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    main.plot(dataset.rcalc, dataset.Gtrunc, color="0.65", lw=1.1, label="Observed")
    main.plot(dataset.rcalc, dataset.Gcalc, color="#164d90", lw=1.5, label="PDFgui fit")
    main.set_ylabel(r"$D(r)$ (data units)")
    main.legend(frameon=False)
    main.set_title(rf"MnO magnetic PDF fit  |  $R_w = {fit.rw:.3f}$", loc="left")
    residual.axhline(0, color="0.7", lw=0.8)
    residual.plot(dataset.rcalc, dataset.Gdiff, lw=1, color="#a33528")
    residual.set_ylabel("Obs. − fit")
    residual.set_xlabel(r"$r$ ($\AA$)")
    figure.savefig(path, dpi=180)
    print(f"R_w: {initial_rw:.5f} -> {fit.rw:.5f}")
    for key in ("ordscale", "parascale"):
        print(f"{key}: {phase.refined.getvar(key):.5f}")
    print(f"Points: {len(dataset.rcalc)}")


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=save_fit_plot.__doc__)
    parser.add_argument("output", type=Path, help="Path for the plot (PNG or PDF)")
    save_fit_plot(parser.parse_args().output)
