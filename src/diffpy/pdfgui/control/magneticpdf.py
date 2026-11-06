"""Small adapters for magnetic PDF calculations with diffpy.mpdf."""

import os
import re

import numpy


def create_mpdf_model(
    mcif,
    rmin,
    rmax,
    rstep,
    normalized=False,
    qmin=0.0,
    qmax=0.0,
    qdamp=0.0,
    magnetic_ions=None,
    magnetic_atoms=None,
):
    """Create an MCIF-backed mPDF calculator and its starting spin state."""
    if not mcif or not os.path.isfile(mcif):
        raise ValueError("A readable magnetic CIF (MCIF) file is required")
    try:
        from diffpy.mpdf import MPDFcalculator, create_from_mcif
        from diffpy.mpdf.magutils import getFFparams
    except ImportError as error:
        raise ImportError("Magnetic PDF calculation requires diffpy.mpdf") from error

    magnetic_structure = create_from_mcif(mcif, rmaxAtoms=max(float(rmax), 1.0))
    magnetic_ions = magnetic_ions or {}
    selected = set(magnetic_atoms or ())
    if magnetic_atoms is not None and not selected:
        raise ValueError("Select at least one magnetic atom in the phase configuration")
    for species_name, species in list(magnetic_structure.species.items()):
        selected_indices = [index for index in species.strucIdxs if index + 1 in selected]
        if magnetic_atoms is not None and not selected_indices:
            del magnetic_structure.species[species_name]
            continue
        if magnetic_atoms is not None:
            species.strucIdxs = numpy.asarray(selected_indices, dtype=int)
        atom_index = int(species.strucIdxs[0]) + 1
        selected_atom_indices = [int(index) + 1 for index in species.strucIdxs]
        ions = {magnetic_ions.get(index) for index in selected_atom_indices}
        ions.discard(None)
        if magnetic_atoms is not None and len(ions) != 1:
            raise ValueError(
                "Every selected magnetic atom needs the same ion form factor within one MCIF species"
            )
        ion = next(iter(ions)) if ions else magnetic_ions.get(atom_index)
        if ion is None:
            raise ValueError(
                "Magnetic ion is required for atom %s (for example Mn2+)" % atom_index
            )
        ion = str(ion).strip()
        ion = re.sub(r"^(\D+)(\d+)\+$", r"\1\2", ion)
        ion = re.sub(r"^(\D+)\+(\d+)$", r"\1\2", ion)
        if getFFparams(ion) == ["none"]:
            raise ValueError("No magnetic form factor is available for %s" % ion)
        species.ffparamkey = ion
    if not magnetic_structure.species:
        raise ValueError("The MCIF file does not contain selected magnetic atoms")
    magnetic_structure.makeAll()
    if not numpy.isfinite(magnetic_structure.spins).all() or not numpy.any(magnetic_structure.spins):
        raise ValueError("The MCIF magnetic moments are missing, non-finite, or zero")

    calculator = MPDFcalculator(
        magstruc=magnetic_structure,
        rmin=rmin,
        rmax=rmax,
        rstep=rstep,
        qdamp=qdamp,
        qmin=qmin if qmax > 0 else -1.0,
        qmax=qmax if qmax > 0 else -1.0,
    )
    return (
        calculator,
        magnetic_structure,
        numpy.asarray(magnetic_structure.spins).copy(),
        bool(normalized),
    )


def rotate_spins_to_angles(spins, theta_degrees, phi_degrees):
    """Rigidly rotate a spin configuration so its first moment has theta/phi."""
    base = numpy.asarray(spins, dtype=float)
    nonzero = numpy.flatnonzero(numpy.linalg.norm(base, axis=1))
    if not len(nonzero):
        raise ValueError("The MCIF has no nonzero magnetic moments")
    reference = base[nonzero[0]] / numpy.linalg.norm(base[nonzero[0]])
    theta, phi = numpy.radians([theta_degrees, phi_degrees])
    target = numpy.array(
        [numpy.sin(theta) * numpy.cos(phi), numpy.sin(theta) * numpy.sin(phi), numpy.cos(theta)]
    )
    cross = numpy.cross(reference, target)
    sine = numpy.linalg.norm(cross)
    cosine = numpy.clip(numpy.dot(reference, target), -1.0, 1.0)
    if sine < 1e-14:
        if cosine > 0:
            return base.copy()
        axis = numpy.cross(reference, [1.0, 0.0, 0.0])
        if numpy.linalg.norm(axis) < 1e-12:
            axis = numpy.cross(reference, [0.0, 1.0, 0.0])
        axis /= numpy.linalg.norm(axis)
        rotation = 2.0 * numpy.outer(axis, axis) - numpy.eye(3)
    else:
        axis = cross / sine
        skew = numpy.array(
            [[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]]
        )
        rotation = numpy.eye(3) + sine * skew + (1.0 - cosine) * numpy.dot(skew, skew)
    return numpy.dot(base, rotation.T)


def calculate_mpdf(
    mcif,
    rmin,
    rmax,
    rstep,
    normalized=False,
    qmin=0.0,
    qmax=0.0,
    qdamp=0.0,
    magnetic_ions=None,
    magnetic_atoms=None,
):
    """Calculate a magnetic PDF from an MCIF file.

    ``magnetic_ions`` maps 1-based phase atom indices to diffpy.mpdf
    form-factor keys, such as ``{1: "Mn2+"}``. The unnormalized ``D(r)``
    is selected by default, matching the quantity commonly measured in
    neutron experiments.
    """
    calculator, magstructure, _, _ = create_mpdf_model(
        mcif, rmin, rmax, rstep, normalized, qmin, qmax, qdamp, magnetic_ions, magnetic_atoms
    )
    r, f_normalized, d_unnormalized = calculator.calc(both=True)
    result = f_normalized if normalized else d_unnormalized
    return numpy.asarray(r), numpy.asarray(result)
